//! Low-depth side paths in mitochondrial assembly graphs (qc_basic_stats/low_depth_paths.py).
//!
//! The genome's depth is the length-weighted median depth of the unitigs that carry
//! mitochondrial protein genes: oatk's own hits on the unitigs (`.annot_mito.txt`) where there
//! are any, else poa's gene calls carried onto unitigs through the unitig map. A connected piece
//! of unitigs below a fifth of that depth, at most 30 kb and linked to the rest of the graph, is
//! an embedded side path (a recombination product or NUMT variant a contig may have walked
//! through); a larger or unlinked one could be a real low-abundance chromosome and is only
//! reported. Gene content plays no part: gene-free chromosomes are as abundant as the rest.
//! The table reports only; nothing is changed.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};

use crate::pyfmt::{py_lines, py_round, repr};
use crate::species;
use crate::unitig_coords::{Table, fasta_lengths};

const LOW_DEPTH_RATIO: f64 = 0.2;
const EMBEDDED_MAX_BP: i64 = 30_000;
const FLAG_MIN_BP: i64 = 20_000;
const FLAG_MIN_FRAC: f64 = 0.10;
const MIN_GENE_SCORE: f64 = 300.0;
/// a unitig carries a gene call if its placement covers at least this much of it
const MIN_CALL_OVERLAP: f64 = 0.5;

const COLUMNS: [&str; 16] = [
    "species",
    "status",
    "resolver",
    "run_prefix",
    "graph_bp",
    "n_unitigs",
    "genome_depth",
    "low_depth_bp",
    "embedded_low_bp",
    "n_embedded_pieces",
    "self_contained_low_bp",
    "embedded_low_frac",
    "assembly_bp_via_low",
    "assembly_frac_via_low",
    "flagged",
    "gene_source",
];

/// Python's `float()` of a string (surrounding whitespace allowed).
fn py_float(s: &str) -> Option<f64> {
    s.trim().parse().ok()
}

/// A graph's segments: depth (KC per base, else SC; none without either), length, neighbours.
struct Graph {
    depth: HashMap<String, Option<f64>>,
    length: HashMap<String, i64>,
    adj: HashMap<String, HashSet<String>>,
}

fn read_graph(gfa: &Path) -> Result<Graph> {
    let text = fs::read_to_string(gfa).with_context(|| format!("reading {}", gfa.display()))?;
    let mut g = Graph { depth: HashMap::new(), length: HashMap::new(), adj: HashMap::new() };
    let short = || format!("{}: a line with too few fields", gfa.display());
    for line in py_lines(&text) {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "S" => {
                let (name, seq) = (f.get(1).with_context(short)?, f.get(2).with_context(short)?);
                let n = seq.len() as i64;
                // tags by their first two characters, the last of a repeated one
                let mut tags: HashMap<&str, &str> = HashMap::new();
                for t in &f[3..] {
                    if t.matches(':').count() >= 2 {
                        let key = t.char_indices().nth(2).map_or(*t, |(i, _)| &t[..i]);
                        tags.insert(key, t.splitn(3, ':').nth(2).unwrap());
                    }
                }
                let num = |k: &str, v: &str| py_float(v).with_context(|| format!("{}: {k} tag not a number: {v:?}", gfa.display()));
                let d = if let Some(v) = tags.get("KC") {
                    if n == 0 {
                        bail!("{}: segment {name} has no sequence to divide its KC by", gfa.display());
                    }
                    Some(num("KC", v)? / n as f64)
                } else if let Some(v) = tags.get("SC") {
                    Some(num("SC", v)?)
                } else {
                    None
                };
                g.depth.insert(name.to_string(), d);
                g.length.insert(name.to_string(), n);
            }
            "L" => {
                let (a, b) = (f.get(1).with_context(short)?, f.get(3).with_context(short)?);
                g.adj.entry(a.to_string()).or_default().insert(b.to_string());
                g.adj.entry(b.to_string()).or_default().insert(a.to_string());
            }
            _ => {}
        }
    }
    Ok(g)
}

/// gene_unitigs: the unitigs oatk's own protein-gene hits of at least MIN_GENE_SCORE lie on.
fn gene_unitigs(annot: &Path) -> Result<HashSet<String>> {
    let text = fs::read_to_string(annot).with_context(|| format!("reading {}", annot.display()))?;
    let mut out = HashSet::new();
    for line in py_lines(&text) {
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() > 13 && !f[0].starts_with("trn") && !f[0].starts_with("rrn") && py_float(f[13]).is_some_and(|s| s >= MIN_GENE_SCORE) {
            out.insert(f[2].to_string());
        }
    }
    Ok(out)
}

/// load_gene_calls: species -> (contig, start, end) of the confident mito protein-gene calls.
fn load_gene_calls(path: &Path) -> Result<HashMap<String, Vec<(String, i64, i64)>>> {
    let mut calls: HashMap<String, Vec<(String, i64, i64)>> = HashMap::new();
    if !path.exists() {
        return Ok(calls);
    }
    let t = Table::read(path)?;
    for r in &t.rows {
        let gene = t.req(r, "gene")?;
        if t.req(r, "organelle")? != "mito" || gene.starts_with("trn") || gene.starts_with("rrn") {
            continue;
        }
        // float() failing skips the call; NaN isn't below the floor, so it stays
        match py_float(t.req(r, "score")?) {
            None => continue,
            Some(s) if s < MIN_GENE_SCORE => continue,
            Some(_) => {}
        }
        calls.entry(t.req(r, "species")?.to_string()).or_default().push((
            t.req(r, "contig_id")?.to_string(),
            t.int(r, "start")?,
            t.int(r, "end")?,
        ));
    }
    Ok(calls)
}

/// gene_unitigs_from_calls: the unitigs whose placement covers at least MIN_CALL_OVERLAP of a
/// gene call; a placement across a circular contig's origin is tested a contig length on too.
fn gene_unitigs_from_calls(calls: &[(String, i64, i64)], map_path: &Path, ctg_lengths: &HashMap<String, i64>) -> Result<HashSet<String>> {
    let mut out = HashSet::new();
    if calls.is_empty() || !map_path.exists() {
        return Ok(out);
    }
    let mut by_ctg: HashMap<&str, Vec<(i64, i64)>> = HashMap::new();
    for (ctg, s, e) in calls {
        by_ctg.entry(ctg).or_default().push(((*s).min(*e), (*s).max(*e)));
    }
    let map = Table::read(map_path)?;
    for r in &map.rows {
        let trim = map.int_or_0(r, "match_trim")?;
        let (us, ue) = (map.int(r, "ctg_start")? + trim, map.int(r, "ctg_end")? - trim);
        let seqid = map.req(r, "ctg_seqid")?;
        let clen = ctg_lengths.get(seqid).copied().unwrap_or(0);
        let shifts: &[i64] = if clen != 0 && ue > clen { &[0, clen] } else { &[0] };
        let hit = by_ctg.get(seqid).is_some_and(|cs| {
            cs.iter().any(|&(s, e)| shifts.iter().any(|&k| ((e + k).min(ue) - (s + k).max(us)) as f64 >= MIN_CALL_OVERLAP * (e - s) as f64))
        });
        if hit {
            out.insert(map.req(r, "unitig")?.to_string());
        }
    }
    Ok(out)
}

/// weighted_median of (value, weight) pairs, sorted as tuples.
fn weighted_median(mut pairs: Vec<(f64, i64)>) -> Option<f64> {
    pairs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let half = pairs.iter().map(|p| p.1).sum::<i64>() as f64 / 2.0;
    let mut acc = 0i64;
    for (v, w) in pairs {
        acc += w;
        if acc as f64 >= half {
            return Some(v);
        }
    }
    None
}

/// scan_one: one mito graph's row, by column.
fn scan_one(species: &str, gfa: &Path, calls: &[(String, i64, i64)], ctg: Option<&Path>, map_dir: &Path) -> Result<HashMap<&'static str, String>> {
    let mut row: HashMap<&'static str, String> = HashMap::new();
    row.insert("species", species.to_string());
    let d = gfa.parent().unwrap_or(Path::new(""));
    let gname = gfa.file_name().unwrap().to_string_lossy();
    let prefix = gname.get(..gname.len().saturating_sub(".mito.gfa".len())).unwrap_or("").to_string();
    let annot = [d.join(format!("{prefix}.annot_mito.txt")), d.join("superseded").join(format!("{prefix}.annot_mito.txt"))]
        .into_iter()
        .find(|p| p.exists());
    let g = read_graph(gfa)?;
    if g.depth.is_empty() || g.depth.values().any(Option::is_none) {
        row.insert("status", "no_depth_tags".into());
        return Ok(row);
    }
    let depth: HashMap<&str, f64> = g.depth.iter().map(|(k, v)| (k.as_str(), v.unwrap())).collect();
    let map_path = map_dir.join(format!("{species}.mito.tsv"));
    let (gene_source, genes) = match &annot {
        Some(a) => ("oatk_annot", gene_unitigs(a)?),
        None => {
            let lengths = match ctg {
                Some(c) if c.exists() => fasta_lengths(c)?,
                _ => HashMap::new(),
            };
            ("gene_calls", gene_unitigs_from_calls(calls, &map_path, &lengths)?)
        }
    };
    let genes: Vec<&String> = genes.iter().filter(|u| depth.contains_key(u.as_str())).collect();
    row.insert("gene_source", gene_source.into());
    if genes.is_empty() {
        row.insert("status", "no_gene_bearing_unitigs".into());
        return Ok(row);
    }
    let genome_depth = weighted_median(genes.iter().map(|u| (depth[u.as_str()], g.length[*u])).collect()).unwrap();
    let low: HashSet<&str> = depth.iter().filter(|(_, d)| **d < LOW_DEPTH_RATIO * genome_depth).map(|(u, _)| *u).collect();
    let no_links = HashSet::new();
    let links = |x: &str| g.adj.get(x).unwrap_or(&no_links);
    let (mut embedded_bp, mut self_bp, mut n_embedded) = (0i64, 0i64, 0usize);
    let mut seen: HashSet<&str> = HashSet::new();
    for &u in &low {
        if seen.contains(u) {
            continue;
        }
        let (mut comp, mut stack): (HashSet<&str>, Vec<&str>) = (HashSet::new(), vec![u]);
        while let Some(x) = stack.pop() {
            if comp.insert(x) {
                stack.extend(links(x).iter().map(String::as_str).filter(|y| low.contains(y)));
            }
        }
        let bp: i64 = comp.iter().map(|x| g.length[*x]).sum();
        let linked = comp.iter().any(|x| links(x).iter().any(|y| !low.contains(y.as_str())));
        seen.extend(&comp);
        if linked && bp <= EMBEDDED_MAX_BP {
            embedded_bp += bp;
            n_embedded += 1;
        } else {
            self_bp += bp;
        }
    }
    let total_bp: i64 = g.length.values().sum();
    let frac = if total_bp != 0 { py_round(embedded_bp as f64 / total_bp as f64, 3) } else { 0.0 };
    row.insert("status", "ok".into());
    row.insert("run_prefix", prefix);
    row.insert("graph_bp", total_bp.to_string());
    row.insert("n_unitigs", depth.len().to_string());
    row.insert("genome_depth", repr(py_round(genome_depth, 1)));
    row.insert("low_depth_bp", low.iter().map(|u| g.length[*u]).sum::<i64>().to_string());
    row.insert("embedded_low_bp", embedded_bp.to_string());
    row.insert("n_embedded_pieces", n_embedded.to_string());
    row.insert("self_contained_low_bp", self_bp.to_string());
    row.insert("embedded_low_frac", repr(frac));
    let flagged = embedded_bp >= FLAG_MIN_BP || frac >= FLAG_MIN_FRAC;
    row.insert("flagged", if flagged { "True" } else { "False" }.into());
    if map_path.exists() {
        let map = Table::read(&map_path)?;
        let (mut placed, mut through_low) = (0i64, 0i64);
        for r in &map.rows {
            let span = map.int(r, "ctg_end")? - map.int(r, "ctg_start")?;
            placed += span;
            if low.contains(map.req(r, "unitig")?) {
                through_low += span;
            }
        }
        row.insert("assembly_bp_via_low", through_low.to_string());
        row.insert("assembly_frac_via_low", if placed != 0 { repr(py_round(through_low as f64 / placed as f64, 3)) } else { String::new() });
    }
    Ok(row)
}

/// low_depth_paths: analysis/qc_basic_stats/results/low_depth_paths.tsv, a row for every mito
/// assembly of the data root `root` with a GFA. `gene_calls`: the calls carried onto unitigs
/// where oatk's own hits are missing (default analysis/denovo_annotation/results/gene_calls.tsv).
///
/// # Errors
/// A missing mito data root, an unreadable input, or a depth tag that isn't a number.
pub fn low_depth_paths(root: &Path, gene_calls: Option<&Path>) -> Result<()> {
    let analysis = root.join("analysis");
    let map_dir = analysis.join("unitig_coords/results/unitig_map");
    let default_calls = analysis.join("denovo_annotation/results/gene_calls.tsv");
    let calls = load_gene_calls(gene_calls.unwrap_or(&default_calls))?;
    let mut out = COLUMNS.join("\t") + "\n";
    let (mut n, mut n_flag) = (0, 0);
    for r in species::discover_all(root, "mito")? {
        let Some(gfa) = &r.gfa else { continue };
        let ctg: Option<PathBuf> = r.ctg_fasta.clone();
        let mut row = scan_one(&r.species, gfa, calls.get(&r.species).map(Vec::as_slice).unwrap_or(&[]), ctg.as_deref(), &map_dir)?;
        let gfatk = ctg.as_deref().is_some_and(|c| {
            fs::metadata(c).is_ok_and(|m| m.len() > 0)
                && fs::read_to_string(c).is_ok_and(|t| py_lines(&t).first().is_some_and(|l| l.contains("resolver=gfatk_resolve")))
        });
        row.insert("resolver", if gfatk { "gfatk_resolve" } else { "oatk_pathfinder" }.into());
        n_flag += usize::from(row.get("flagged").is_some_and(|f| f == "True"));
        let cells: Vec<&str> = COLUMNS.iter().map(|c| row.get(c).map_or("", String::as_str)).collect();
        out.push_str(&(cells.join("\t") + "\n"));
        n += 1;
    }
    let path = analysis.join("qc_basic_stats/results/low_depth_paths.tsv");
    fs::create_dir_all(path.parent().unwrap())?;
    fs::write(&path, out).with_context(|| format!("writing {}", path.display()))?;
    eprintln!("[info] low_depth_paths: {n} mito graphs, {n_flag} flagged -> {}", path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weighted_median_as_the_python() {
        // half the weight is 5: reached at the second pair
        assert_eq!(weighted_median(vec![(30.0, 4), (10.0, 2), (20.0, 4)]), Some(20.0));
        assert_eq!(weighted_median(vec![(10.0, 5), (20.0, 5)]), Some(10.0));
        assert_eq!(weighted_median(vec![]), None);
    }
}
