//! The rows orfedit corrects: each gene call that has a profile, with its extra mito copies
//! (hits_to_correct, build_manifest and their helpers in editing/scan.py).

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};

use crate::{species, tsv};

/// Between a gene and its copy's place in an orfedit gene label: `<gene>|<contig>:<start>-<end>`.
pub const COPY_SEP: char = '|';
/// A hit other than a gene's best is corrected as a copy of its own when it covers at least
/// this much of the HMM.
const MIN_COPY_SPAN: f64 = 0.5;
/// Extra copies are mito only.
const COPY_ORGANELLES: [&str; 1] = ["mito"];

/// A row of gene_calls.tsv, as `pd.read_csv` types it.
#[derive(Clone, Debug)]
pub struct GeneCall {
    pub species: String,
    pub organelle: String,
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub gene: String,
    /// NaN where missing
    pub score: f64,
    pub strand: String,
    /// (hmm_from, hmm_to, model_len), if none is missing
    pub span: Option<(f64, f64, f64)>,
}

/// A manifest row (orfedit scan-batch's input).
#[derive(Clone, Debug)]
pub struct Row {
    pub species: String,
    pub organelle: String,
    /// the copy label
    pub gene: String,
    pub fasta: String,
    pub profile: String,
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub strand: String,
}

fn number(s: &str) -> f64 {
    if tsv::is_na(s) { f64::NAN } else { s.trim().parse().unwrap_or(f64::NAN) }
}

pub fn read_gene_calls(path: &Path) -> Result<Vec<GeneCall>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut lines = text.lines().filter(|l| !l.is_empty());
    let cols: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let at = |c: &str| cols.iter().position(|x| *x == c);
    let need = |c: &str| at(c).with_context(|| format!("{}: no {c} column", path.display()));
    let (sp, org, ctg, st, en, gene, score, strand) = (
        need("species")?,
        need("organelle")?,
        need("contig_id")?,
        need("start")?,
        need("end")?,
        need("gene")?,
        need("score")?,
        need("strand")?,
    );
    let span_cols = (at("hmm_from"), at("hmm_to"), at("model_len"));
    let mut out = Vec::new();
    for (i, line) in lines.enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        let field = |k: usize| f.get(k).copied().unwrap_or("");
        let int = |k: usize| -> Result<i64> {
            field(k).trim().parse().with_context(|| format!("{}:{}: bad number {:?}", path.display(), i + 2, field(k)))
        };
        let span = match span_cols {
            (Some(a), Some(b), Some(c)) => {
                let v = (number(field(a)), number(field(b)), number(field(c)));
                (!v.0.is_nan() && !v.1.is_nan() && !v.2.is_nan()).then_some(v)
            }
            _ => None,
        };
        out.push(GeneCall {
            species: field(sp).to_string(),
            organelle: field(org).to_string(),
            contig: field(ctg).to_string(),
            start: int(st)?,
            end: int(en)?,
            gene: field(gene).to_string(),
            score: number(field(score)),
            strand: field(strand).to_string(),
            span,
        });
    }
    Ok(out)
}

/// `sort_values(ascending=False, kind="stable")`: highest first, equal ones in their order,
/// NaN last.
fn desc_nan_last(a: f64, b: f64) -> Ordering {
    match (a.is_nan(), b.is_nan()) {
        (false, false) => b.partial_cmp(&a).unwrap(),
        (true, false) => Ordering::Greater,
        (false, true) => Ordering::Less,
        (true, true) => Ordering::Equal,
    }
}

/// scan.hits_to_correct: per species and gene, the best-scoring hit, plus (mito) every other
/// covering at least MIN_COPY_SPAN of the HMM that overlaps neither a hit already taken nor a
/// stronger hit of another gene; species and genes in the order of their best hits.
fn hits_to_correct<'a>(calls: &'a [GeneCall], organelle: &str, genes: &BTreeSet<String>) -> Vec<&'a GeneCall> {
    let org: Vec<&GeneCall> = calls.iter().filter(|c| c.organelle == organelle).collect();
    let mut sub: Vec<&GeneCall> = org.iter().copied().filter(|c| genes.contains(&c.gene)).collect();
    if sub.is_empty() {
        return sub;
    }
    let has_span = COPY_ORGANELLES.contains(&organelle);
    let mut by_contig: HashMap<(&str, &str), Vec<&GeneCall>> = HashMap::new();
    for c in &org {
        by_contig.entry((&c.species, &c.contig)).or_default().push(c);
    }
    sub.sort_by(|a, b| desc_nan_last(a.score, b.score));
    let mut order: Vec<(&str, &str)> = Vec::new();
    let mut groups: HashMap<(&str, &str), Vec<&GeneCall>> = HashMap::new();
    for c in &sub {
        let k = (c.species.as_str(), c.gene.as_str());
        groups
            .entry(k)
            .or_insert_with(|| {
                order.push(k);
                Vec::new()
            })
            .push(c);
    }
    let mut keep = Vec::new();
    for k in order {
        let mut taken: Vec<&GeneCall> = Vec::new();
        for &h in &groups[&k] {
            if !taken.is_empty() {
                let Some((from, to, len)) = h.span.filter(|_| has_span) else { continue };
                if !((to - from + 1.0) >= MIN_COPY_SPAN * len) {
                    continue;
                }
                if taken.iter().any(|t| t.contig == h.contig && t.start <= h.end && h.start <= t.end) {
                    continue;
                }
                let here = &by_contig[&(h.species.as_str(), h.contig.as_str())];
                if here.iter().any(|x| x.gene != h.gene && x.start <= h.end && h.start <= x.end && x.score > h.score) {
                    continue;
                }
            }
            taken.push(h);
            keep.push(h);
        }
    }
    keep
}

pub fn copy_label(gene: &str, contig: &str, start: i64, end: i64) -> String {
    format!("{gene}{COPY_SEP}{contig}:{start}-{end}")
}

/// The `*.pssm` files in `dir`, sorted (none if it is missing).
pub fn pssm_files(dir: &Path) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .map(|rd| rd.flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "pssm")).collect())
        .unwrap_or_default();
    v.sort();
    v
}

/// scan.profile_paths: {gene: profile} for one organelle; each gene from the first of `dirs`
/// (each holding <organelle>/<gene>.pssm) that has it.
pub fn profile_paths(dirs: &[PathBuf], organelle: &str) -> BTreeMap<String, PathBuf> {
    let mut found = BTreeMap::new();
    for d in dirs {
        for p in pssm_files(&d.join(organelle)) {
            let stem = p.file_stem().unwrap().to_string_lossy().into_owned();
            found.entry(stem).or_insert(p);
        }
    }
    found
}

/// scan.build_manifest: the manifest rows of `organelles` (in that order), for the species in
/// `species_filter` if given, with profiles from `dirs` (in priority order).
pub fn build_manifest(
    root: &Path,
    calls: &[GeneCall],
    organelles: &[&str],
    species_filter: Option<&HashSet<String>>,
    dirs: &[PathBuf],
) -> Result<Vec<Row>> {
    let mut rows = Vec::new();
    for &organelle in organelles {
        let profiles = profile_paths(dirs, organelle);
        if profiles.is_empty() {
            let where_: Vec<String> = dirs.iter().map(|d| d.join(organelle).display().to_string()).collect();
            eprintln!("[warn] {organelle}: no profiles in {}", where_.join(", "));
            continue;
        }
        let genes: BTreeSet<String> = profiles.keys().cloned().collect();
        let hits = hits_to_correct(calls, organelle, &genes);
        let data_root = root.join("data").join(species::data_dir(organelle));
        let mut fasta_of: HashMap<&str, Option<String>> = HashMap::new();
        for h in hits {
            if species_filter.is_some_and(|f| !f.contains(&h.species)) {
                continue;
            }
            if !fasta_of.contains_key(h.species.as_str()) {
                let a = species::resolve_species(&data_root.join(&h.species), organelle)?;
                fasta_of.insert(&h.species, a.map(|a| a.ctg_fasta.to_string_lossy().into_owned()));
            }
            let Some(fasta) = fasta_of[h.species.as_str()].clone() else { continue };
            rows.push(Row {
                species: h.species.clone(),
                organelle: organelle.to_string(),
                gene: copy_label(&h.gene, &h.contig, h.start, h.end),
                fasta,
                profile: profiles[&h.gene].to_string_lossy().into_owned(),
                contig: h.contig.clone(),
                start: h.start,
                end: h.end,
                strand: h.strand.clone(),
            });
        }
    }
    Ok(rows)
}

/// scan.without_genes: the rows but the mito ones for `genes`.
pub fn without_genes(rows: Vec<Row>, genes: &BTreeSet<String>) -> Vec<Row> {
    if genes.is_empty() {
        return rows;
    }
    rows.into_iter()
        .filter(|r| !(r.organelle == "mito" && genes.contains(r.gene.split(COPY_SEP).next().unwrap_or(""))))
        .collect()
}

/// scan.write_manifest (for the record: the port hands orfedit the rows, not the file).
pub fn write_manifest(rows: &[Row], path: &Path) -> Result<()> {
    let mut s = String::from("species\torganelle\tgene\tfasta\tprofile\tcontig\tstart\tend\tstrand\n");
    for r in rows {
        s += &format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.species, r.organelle, r.gene, r.fasta, r.profile, r.contig, r.start, r.end, r.strand
        );
    }
    std::fs::write(path, s).with_context(|| format!("writing {}", path.display()))
}
