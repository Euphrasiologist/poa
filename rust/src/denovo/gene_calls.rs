//! gene_calls.tsv from the combined GFFs (denovo_annotation/gene_calls.py): one row per oatkDB
//! gene hit, tRNA and rRNA, 0-based half-open, with the oatkDB hits' model coordinates; a split
//! mito ccmFn relabelled ccmFn1/ccmFn2.
//!
//! Output: analysis/denovo_annotation/results/gene_calls.tsv (and work/gene_calls.new.tsv)

use std::collections::HashMap;
use std::path::Path;

use anyhow::Result;

use super::write_atomic;
use crate::{pyfmt, species, tsv};

const COLUMNS: [&str; 12] =
    ["species", "organelle", "contig_id", "start", "end", "gene", "score", "strand", "source", "hmm_from", "hmm_to", "model_len"];

const AA_3TO1: &[(&str, &str)] = &[
    ("Ala", "A"), ("Arg", "R"), ("Asn", "N"), ("Asp", "D"), ("Cys", "C"), ("Gln", "Q"), ("Glu", "E"), ("Gly", "G"),
    ("His", "H"), ("Ile", "I"), ("Leu", "L"), ("Lys", "K"), ("Met", "M"), ("Phe", "F"), ("Pro", "P"), ("Ser", "S"),
    ("Thr", "T"), ("Trp", "W"), ("Tyr", "Y"), ("Val", "V"), ("SeC", "U"), ("Sup", "X"), ("Pseudo", "X"),
];

fn rrna_name(organelle: &str, name: &str) -> Option<&'static str> {
    let table: &[(&str, &str)] = if organelle == "mito" {
        &[("16S_rRNA", "rrn18"), ("23S_rRNA", "rrn26"), ("5S_rRNA", "rrn5"), ("4.5S_rRNA", "rrn4")]
    } else {
        &[("16S_rRNA", "rrn16"), ("23S_rRNA", "rrn23"), ("5S_rRNA", "rrn5"), ("4.5S_rRNA", "rrn4.5")]
    };
    table.iter().find(|(k, _)| *k == name).map(|(_, v)| *v)
}

/// (contig, target, env_lo, env_hi) -> (hmm_from, hmm_to, model_len)
type Models = HashMap<(String, String, i64, i64), (i64, i64, i64)>;

/// gene_calls.read_tblout_models, from a filtered tblout (the last of equal keys wins)
fn read_tblout_models(path: &Path) -> Result<Models> {
    let mut out = Models::new();
    if !path.exists() {
        return Ok(out);
    }
    for line in std::fs::read_to_string(path)?.lines() {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split_whitespace().collect();
        let n = |i: usize| -> Result<i64> { Ok(f.get(i).copied().unwrap_or("").parse()?) };
        let (env_a, env_b) = (n(8)?, n(9)?);
        out.insert((f[2].to_string(), f[0].to_string(), env_a.min(env_b), env_a.max(env_b)), (n(4)?, n(5)?, n(10)?));
    }
    Ok(out)
}

fn parse_attrs(s: &str) -> HashMap<&str, &str> {
    s.trim().trim_end_matches(';').split(';').filter_map(|kv| kv.split_once('=')).collect()
}

#[derive(Debug, Clone)]
struct Row {
    species: String,
    organelle: String,
    contig: String,
    start: i64,
    end: i64,
    gene: String,
    score: f64,
    strand: String,
    source: String,
    /// (hmm_from, hmm_to, model_len) of an oatkDB hit
    model: Option<(i64, i64, i64)>,
}

fn gff_to_rows(path: &Path, species: &str, organelle: &str, nhmmscan_dir: &Path) -> Result<Vec<Row>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    let models = read_tblout_models(&nhmmscan_dir.join(format!("{species}.{organelle}.filtered.tblout")))?;
    let mut rows = Vec::new();
    for line in std::fs::read_to_string(path)?.lines() {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let (contig, source, feature, start, end, score_s, strand) = (f[0], f[1], f[2], f[3], f[4], f[5], f[6]);
        let attrs = parse_attrs(f[8]);
        let gene = if source == "oatkDB" {
            match attrs.get("target_name") {
                Some(g) => g.to_string(),
                None => continue,
            }
        } else if source == "tRNAscan-SE" {
            if feature != "tRNA" {
                continue;
            }
            let isotype = attrs.get("isotype").copied().unwrap_or("Undet");
            let anticodon = attrs.get("anticodon").copied().unwrap_or("NNN");
            if ["Undet", "Sup", "Pseudo"].contains(&isotype) || anticodon.contains('N') {
                continue;
            }
            let Some((_, aa1)) = AA_3TO1.iter().find(|(k, _)| *k == isotype) else { continue };
            format!("trn{aa1}-{}", anticodon.replace('T', "U"))
        } else if source.starts_with("barrnap") {
            if feature != "rRNA" {
                continue;
            }
            match rrna_name(organelle, attrs.get("Name").copied().unwrap_or("")) {
                Some(g) => g.to_string(),
                None => continue,
            }
        } else {
            continue;
        };
        let score = score_s.trim().parse::<f64>().unwrap_or(f64::NAN);
        let (start, end): (i64, i64) = (start.trim().parse()?, end.trim().parse()?);
        let model =
            if source == "oatkDB" { models.get(&(contig.to_string(), gene.clone(), start, end)).copied() } else { None };
        rows.push(Row {
            species: species.to_string(),
            organelle: organelle.to_string(),
            contig: contig.to_string(),
            start: start - 1,
            end,
            gene,
            score,
            strand: strand.to_string(),
            source: source.split(':').next().unwrap_or("").to_string(),
            model,
        });
    }
    Ok(rows)
}

const SPLIT_GENE: &str = "ccmFn";
const SPLIT_NAMES: [&str; 2] = ["ccmFn1", "ccmFn2"];
const SPLIT_MAX_SPAN: f64 = 0.8;
const SPLIT_MAX_HMM_GAP: i64 = 100;
const SPLIT_MIN_DISTANCE: i64 = 500;
const SPLIT_MIN_SCORE: f64 = 200.0;

/// The first row with the highest score (Python's max).
fn first_max<'a>(rows: &[&'a Row]) -> Option<&'a Row> {
    let mut best: Option<&Row> = None;
    for r in rows {
        if best.is_none_or(|b| r.score > b.score) {
            best = Some(r);
        }
    }
    best
}

/// gene_calls.relabel_split_ccmfn: one species' mito ccmFn hits renamed ccmFn1/ccmFn2 when the
/// gene is split; the number renamed.
fn relabel_split_ccmfn(rows: &mut [Row]) -> usize {
    let idx: Vec<usize> = (0..rows.len())
        .filter(|&i| {
            let r = &rows[i];
            r.organelle == "mito" && r.gene == SPLIT_GENE && r.source == "oatkDB" && r.model.is_some()
        })
        .collect();
    if idx.is_empty() {
        return 0;
    }
    let m = |r: &Row| r.model.unwrap();
    if idx.iter().any(|&i| {
        let (from, to, len) = m(&rows[i]);
        (to - from + 1) as f64 >= SPLIT_MAX_SPAN * len as f64
    }) {
        return 0;
    }
    let hits: Vec<&Row> = idx.iter().map(|&i| &rows[i]).collect();
    let strong: Vec<&Row> = hits.iter().copied().filter(|r| r.score >= SPLIT_MIN_SCORE).collect();
    let n_side: Vec<&Row> = strong
        .iter()
        .copied()
        .filter(|r| {
            let (from, to, len) = m(r);
            (from as f64) < 0.2 * len as f64 && (to as f64) < 0.75 * len as f64
        })
        .collect();
    let c_side: Vec<&Row> = strong
        .iter()
        .copied()
        .filter(|r| {
            let (from, _, len) = m(r);
            from as f64 > 0.5 * len as f64
        })
        .collect();
    let (Some(n), Some(c)) = (first_max(&n_side), first_max(&c_side)) else { return 0 };
    if (m(c).0 - m(n).1).abs() > SPLIT_MAX_HMM_GAP {
        return 0;
    }
    let apart = n.contig != c.contig || n.start.max(c.start) - n.end.min(c.end) >= SPLIT_MIN_DISTANCE;
    if !apart {
        return 0;
    }
    let breakpoint = (m(n).1 + m(c).0) as f64 / 2.0;
    for &i in &idx {
        let (from, to, _) = m(&rows[i]);
        rows[i].gene = SPLIT_NAMES[usize::from(((from + to) as f64 / 2.0) >= breakpoint)].to_string();
    }
    idx.len()
}

pub fn run(root: &Path, organelles: &[String]) -> Result<()> {
    species::check_organelles(organelles)?;
    let analysis = root.join("analysis");
    let work = analysis.join("denovo_annotation/work");
    let gff_dir = analysis.join("denovo_annotation/results/gff");
    let mut all = Vec::new();
    for organelle in organelles {
        let (mut n_species, mut n_split) = (0, 0);
        for a in species::assemblies(root, organelle, None)? {
            let gff = gff_dir.join(format!("{}.{organelle}.gff", a.species));
            let mut rows = gff_to_rows(&gff, &a.species, organelle, &work.join("nhmmscan"))?;
            if relabel_split_ccmfn(&mut rows) > 0 {
                n_split += 1;
            }
            if !rows.is_empty() {
                all.extend(rows);
                n_species += 1;
            }
        }
        eprintln!("[info] build_gene_calls: {organelle}: {n_species} species with >=1 call");
        if n_split > 0 {
            eprintln!("[info] build_gene_calls: {organelle}: {n_split} species with ccmFn split into ccmFn1/ccmFn2");
        }
    }
    let mut text = COLUMNS.join("\t") + "\n";
    for r in &all {
        let (from, to, len) = match r.model {
            Some((a, b, c)) => (a.to_string(), b.to_string(), c.to_string()),
            None => Default::default(),
        };
        let row = [
            r.species.clone(),
            r.organelle.clone(),
            r.contig.clone(),
            r.start.to_string(),
            r.end.to_string(),
            r.gene.clone(),
            pyfmt::repr(r.score),
            r.strand.clone(),
            r.source.clone(),
            from,
            to,
            len,
        ];
        text += &row.join("\t");
        text.push('\n');
    }
    std::fs::create_dir_all(&work)?;
    std::fs::write(work.join("gene_calls.new.tsv"), &text)?;
    let out = analysis.join("denovo_annotation/results/gene_calls.tsv");
    std::fs::create_dir_all(out.parent().unwrap())?;
    // io_utils.merge_species_scoped_tsv, unscoped: the new table through pandas
    write_atomic(&out, tsv::pandas_str_roundtrip(&text).as_bytes())?;
    eprintln!("[info] build_gene_calls: {} rows (full rewrite) -> {}", all.len(), out.display());
    Ok(())
}
