//! The graph-only linearisation steps of the Python poa (linearize/src/01, 02 and 04): a linear
//! representation of every assembly graph (gfatk 0.9.0's `linear -e`, as a library), the species
//! that get the read-based `gfatk resolve` tier, and the summary of what that tier resolved.
//! Outputs go to ROOT/analysis/linearize/{results,work} as the Python writes them, byte for byte.

use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use regex::Regex;

use super::Scope;
use super::table::{self, Table, V};
use crate::frame::Frame;
use crate::pyfmt::py_round;
use crate::species::{self, data_dir};

const LINEAR_COLS: [&str; 11] = [
    "species",
    "organelle",
    "subgraph_id",
    "path",
    "n_segments",
    "coverage",
    "is_circular",
    "length_bp",
    "n_orphan_nodes",
    "orphan_bp",
    "pct_subgraph_explained",
];
const KEY: [&str; 2] = ["species", "organelle"];
const RESOLVE_COLS: [&str; 7] = ["species", "organelle", "n_circuits", "n_bubble_arms", "circuit_id", "n_segments", "length_bp"];

/// 01_gfatk_linear.py's reading of a `gfatk linear -e` header. With gfatk 0.9.0 a walk's header
/// (`gfatk_linear:path=...:coverage=N subgraph-K:is_circular-B`) leaves `node` holding the
/// subgraph suffix, so a walk reads as subgraph 1 with no circularity; kept as the Python has it.
static HEADER_RE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(
        r"^(?:gfatk_linear:path=(?P<path>[^:]+):coverage=(?P<coverage>\d+)\s+)?(?P<node>\S+)?(?:\s+subgraph-(?P<subgraph>\d+):is_circular-(?P<circular>true|false))?$",
    )
    .unwrap()
});
/// A gfatk resolve circuit header (0.6+ appends :circular= and :path=; 0.7's repeat-run fields sit
/// inside the lazy circular= group).
pub(super) static CIRCUIT_RE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^.+_circuit(?P<circuit>\d+):n_segments=(?P<n_segments>\d+):bp=(?P<bp>\d+)(?::circular=\S+?)?(?::path=\S+)?$").unwrap()
});

/// ROOT/analysis/linearize
fn module_dir(s: &Scope) -> PathBuf {
    s.root.join("analysis/linearize")
}

/// What `gfatk linear -e -n THRESHOLD GFA` writes to stdout (gfatk 0.9.0 as a library), or None
/// where it fails.
fn gfatk_linear(gfa: &Path, node_threshold: usize) -> Option<String> {
    if gfa.extension().is_none_or(|e| e != "gfa") {
        return None;
    }
    let g = gfatk::Gfa::new(gfatk::Input::open(gfa).ok()?).ok()?;
    let options = gfatk::linear::Options { node_coverage: false, per_subgraph: true, node_threshold };
    let result = gfatk::linear::linearise(&g, &options).ok()?;
    let lookup = g.link_lookup().ok()?;
    let mut out = Vec::new();
    for piece in &result.pieces {
        piece.write(&g, &lookup, &mut out).ok()?;
    }
    String::from_utf8(out).ok()
}

/// run_gfatk_linear's records: (header, sequence), the header without '>' and stripped.
fn records(stdout: &str) -> Vec<(String, String)> {
    let mut recs = Vec::new();
    let mut cur: Option<(String, String)> = None;
    for line in stdout.lines() {
        if let Some(h) = line.strip_prefix('>') {
            recs.extend(cur.take());
            cur = Some((h.trim().to_string(), String::new()));
        } else if let Some((_, seq)) = cur.as_mut() {
            seq.push_str(line.trim());
        }
    }
    recs.extend(cur);
    recs
}

/// summarize_species: one FASTA record and one summary row per subgraph (its best walk, or its
/// lone segment), with how much of the subgraph it leaves out.
fn summarize(species: &str, organelle: &str, recs: &[(String, String)]) -> (Vec<(String, String)>, Vec<Vec<V>>) {
    struct Parsed<'a> {
        path: Option<String>,
        coverage: Option<String>,
        node: Option<String>,
        circular: Option<String>,
        seq: &'a str,
    }
    let mut by_subgraph: BTreeMap<u64, (String, Vec<Parsed>)> = BTreeMap::new();
    for (header, seq) in recs {
        let Some(m) = HEADER_RE.captures(header) else {
            eprintln!("[warn] {species} ({organelle}): unparsed gfatk linear header: {header:?}");
            continue;
        };
        let g = |n: &str| m.name(n).map(|x| x.as_str().to_string());
        let sub = g("subgraph").unwrap_or_else(|| "1".into());
        let n: u64 = sub.parse().expect("digits");
        by_subgraph.entry(n).or_insert_with(|| (sub, Vec::new())).1.push(Parsed {
            path: g("path"),
            coverage: g("coverage"),
            node: g("node"),
            circular: g("circular"),
            seq,
        });
    }
    let (mut fasta, mut rows) = (Vec::new(), Vec::new());
    for (sub, entries) in by_subgraph.into_values() {
        let walk = entries.iter().find(|e| e.path.is_some());
        let (e, path, n_segments, coverage, orphans): (&Parsed, String, i64, Option<i64>, Vec<&Parsed>) = match walk {
            Some(e) => {
                let path = e.path.clone().unwrap();
                let n = path.split(',').count() as i64;
                let cov = e.coverage.as_deref().and_then(|c| c.parse().ok());
                (e, path, n, cov, entries.iter().filter(|x| x.path.is_none()).collect())
            }
            None if entries.len() == 1 => {
                let e = &entries[0];
                (e, format!("{}+", e.node.as_deref().unwrap_or("None")), 1, None, Vec::new())
            }
            None => {
                eprintln!(
                    "[warn] {species} ({organelle}) subgraph {sub}: no resolved path among {} records, skipping",
                    entries.len()
                );
                continue;
            }
        };
        let length = e.seq.chars().count() as i64;
        let orphan_bp: i64 = orphans.iter().map(|o| o.seq.chars().count() as i64).sum();
        let pct = (length + orphan_bp != 0).then(|| py_round(length as f64 / (length + orphan_bp) as f64, 4));
        let header = format!(
            "{species}.{organelle}.subgraph{sub} path={path} coverage={} circular={} length={length}",
            coverage.map_or("NA".to_string(), |c| c.to_string()),
            e.circular.as_deref().unwrap_or("unknown")
        );
        fasta.push((header, e.seq.to_string()));
        rows.push(vec![
            V::str(species),
            V::str(organelle),
            V::Str(sub),
            V::Str(path),
            V::Int(n_segments),
            V::opt_int(coverage),
            V::opt_str(e.circular.clone()),
            V::Int(length),
            V::Int(orphans.len() as i64),
            V::Int(orphan_bp),
            V::opt_float(pct),
        ]);
    }
    (fasta, rows)
}

/// write_fasta: the records, 70 bases a line, by way of PATH.tmp.
fn write_fasta(path: &Path, recs: &[(String, String)]) -> Result<()> {
    let mut s = String::new();
    for (h, seq) in recs {
        s += &format!(">{h}\n");
        let chars: Vec<char> = seq.chars().collect();
        for chunk in chars.chunks(70) {
            s.extend(chunk);
            s.push('\n');
        }
    }
    table::write_atomic(path, &s)
}

/// 01_gfatk_linear.py: results/linear/ORGANELLE/SPECIES.linear.fasta and
/// results/linear_summary.tsv, for every species with a graph whose FASTA is older than its
/// graph (or all, --force).
pub fn linear(s: &Scope, node_threshold: usize) -> Result<()> {
    let dir = module_dir(s).join("results");
    let summary = dir.join("linear_summary.tsv");
    let (existing, keys) = table::load_existing(&summary, &KEY)?;
    let mut todo = Vec::new();
    let (mut skipped, mut no_gfa) = (0, 0);
    for &o in &s.organelles {
        for (name, f) in species::discover_dirs(&s.root, o, s.species.as_ref())? {
            let Some(gfa) = f.and_then(|f| f.gfa) else {
                no_gfa += 1;
                continue;
            };
            let fasta = dir.join("linear").join(o).join(format!("{name}.linear.fasta"));
            if table::needs_recompute(&[name.clone(), o.to_string()], &keys, &fasta, &gfa, s.force) {
                todo.push((name, o, gfa, fasta));
            } else {
                skipped += 1;
            }
        }
    }
    // each species' FASTA written as soon as it is made (a file of its own), so memory follows the
    // largest graph, not the whole dataset; only the summary rows are kept, in todo's order
    let results: Vec<Option<Vec<Vec<V>>>> = todo
        .par_iter()
        .map(|(sp, o, gfa, fasta)| -> Result<Option<Vec<Vec<V>>>> {
            let Some(out) = gfatk_linear(gfa, node_threshold).filter(|o| !records(o).is_empty()) else {
                eprintln!("[warn] {sp} ({o}): gfatk linear produced nothing");
                return Ok(None);
            };
            let (recs, rows) = summarize(sp, o, &records(&out));
            if recs.is_empty() {
                return Ok(None);
            }
            write_fasta(fasta, &recs)?;
            Ok(Some(rows))
        })
        .collect::<Result<_>>()?;
    let (mut ok, mut errors) = (0, 0);
    let mut new_rows = Vec::new();
    let mut recomputed = HashSet::new();
    for ((sp, o, _, _), r) in todo.iter().zip(results) {
        recomputed.insert(vec![sp.clone(), o.to_string()]);
        match r {
            Some(rows) => {
                new_rows.extend(rows);
                ok += 1;
            }
            None => errors += 1,
        }
    }
    let mut out = Table::new(&LINEAR_COLS);
    out.rows = existing
        .rows
        .iter()
        .filter(|r| !recomputed.contains(&existing.key(r, &KEY)))
        .map(|r| existing.select(r, &LINEAR_COLS))
        .collect();
    out.rows.extend(new_rows);
    table::write_atomic(&summary, &out.to_csv(true))?;
    eprintln!(
        "[info] gfatk_linear: ok={ok} skipped={skipped} no_gfa={no_gfa} error={errors} -> {}, {}",
        dir.join("linear").display(),
        summary.display()
    );
    Ok(())
}

/// 02_select_resolve_targets.py: work/resolve_targets.tsv, the species and organelles whose QC
/// reasons contain `reason` and that have a graph.
pub fn resolve_targets(s: &Scope, reason: &str, out: Option<&Path>) -> Result<()> {
    let qc_path = s.results().join("qc_summary.tsv");
    let qc = Frame::read_tsv(&qc_path)?;
    let out = out.map_or_else(|| module_dir(s).join("work/resolve_targets.tsv"), Path::to_path_buf);
    let mut t = Table::new(&["species", "organelle", "gfa"]);
    let (mut matched, mut no_gfa) = (0, 0);
    for r in 0..qc.len() {
        if !qc.get(r, "status_reasons").unwrap_or("").contains(reason) {
            continue;
        }
        matched += 1;
        let (Some(sp), Some(o)) = (qc.get(r, "species"), qc.get(r, "organelle")) else { continue };
        if s.species.as_ref().is_some_and(|f| !f.contains(sp)) {
            continue;
        }
        let dir = s.root.join("data").join(data_dir(o)).join(sp);
        match species::resolve_files(&dir, o)?.and_then(|f| f.gfa) {
            Some(gfa) => t.rows.push(vec![V::str(sp), V::str(o), V::str(gfa.to_string_lossy())]),
            None => {
                no_gfa += 1;
                eprintln!("[warn] {sp} ({o}): matched '{reason}' but has no GFA - skipped");
            }
        }
    }
    if let Some(d) = out.parent() {
        fs::create_dir_all(d)?;
    }
    fs::write(&out, t.to_csv(false)).with_context(|| format!("writing {}", out.display()))?;
    eprintln!("[info] select_resolve_targets: matched={matched} usable={} no_gfa={no_gfa} -> {}", t.rows.len(), out.display());
    Ok(())
}

/// parse_resolve_fasta: (circuit id, segments, length) per circuit header, and the bubble arms.
fn parse_resolve_fasta(path: &Path) -> Result<(Vec<(String, i64, i64)>, i64)> {
    let (mut circuits, mut arms) = (Vec::new(), 0);
    if fs::metadata(path).map_or(true, |m| m.len() == 0) {
        return Ok((circuits, arms));
    }
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    for line in text.lines() {
        let Some(h) = line.strip_prefix('>') else { continue };
        let h = h.trim();
        if h.starts_with("bubble_arm:") {
            arms += 1;
            continue;
        }
        if h.starts_with("unresolved_segment:") {
            continue;
        }
        let Some(m) = CIRCUIT_RE.captures(h) else {
            eprintln!("[warn] unparsed gfatk resolve header in {}: {h:?}", path.display());
            continue;
        };
        circuits.push((m["circuit"].to_string(), m["n_segments"].parse()?, m["bp"].parse()?));
    }
    Ok((circuits, arms))
}

/// 04_summarize_resolve.py: results/resolve_summary.tsv, a row per resolved circuit of each
/// target with output (one with n_circuits 0 where nothing resolved).
pub fn resolve_summary(s: &Scope, targets: Option<&Path>, out: Option<&Path>) -> Result<()> {
    let dir = module_dir(s);
    let targets = targets.map_or_else(|| dir.join("work/resolve_targets.tsv"), Path::to_path_buf);
    let out = out.map_or_else(|| dir.join("results/resolve_summary.tsv"), Path::to_path_buf);
    if !targets.exists() {
        bail!("targets not found: {} (run resolve-targets first)", targets.display());
    }
    let text = fs::read_to_string(&targets).with_context(|| format!("reading {}", targets.display()))?;
    let mut t = Table::new(&RESOLVE_COLS);
    let (mut resolved, mut unresolved, mut missing) = (0, 0, 0);
    for line in text.split_inclusive('\n').skip(1) {
        let f: Vec<&str> = line.strip_suffix('\n').unwrap_or(line).split('\t').collect();
        let [species, organelle, _gfa] = f[..] else { bail!("{}: not three columns: {line:?}", targets.display()) };
        let fasta = dir.join("results/resolve").join(organelle).join(format!("{species}.resolve.fasta"));
        if !fasta.exists() {
            missing += 1;
            continue;
        }
        let (circuits, arms) = parse_resolve_fasta(&fasta)?;
        let base = [V::str(species), V::str(organelle)];
        if circuits.is_empty() {
            t.rows.push([&base[..], &[V::Int(0), V::Int(arms), V::Na, V::Na, V::Na]].concat());
            unresolved += 1;
            continue;
        }
        let n = circuits.len() as i64;
        for (id, segs, bp) in circuits {
            t.rows.push([&base[..], &[V::Int(n), V::Int(arms), V::Str(id), V::Int(segs), V::Int(bp)]].concat());
        }
        resolved += 1;
    }
    if let Some(d) = out.parent() {
        fs::create_dir_all(d)?;
    }
    fs::write(&out, t.to_csv(false)).with_context(|| format!("writing {}", out.display()))?;
    eprintln!(
        "[info] summarize_resolve: resolved={resolved} unresolved={unresolved} not_yet_run={missing} -> {}",
        out.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn walk_headers_read_as_the_python_reads_them() {
        // gfatk 0.9.0 headers, checked against 01_gfatk_linear.py's HEADER_RE
        let c = HEADER_RE.captures("gfatk_linear:path=u27-,u28+:coverage=511 subgraph-2:is_circular-false").unwrap();
        assert_eq!(c.name("path").unwrap().as_str(), "u27-,u28+");
        assert_eq!(c.name("node").unwrap().as_str(), "subgraph-2:is_circular-false");
        assert!(c.name("subgraph").is_none() && c.name("circular").is_none());
        let c = HEADER_RE.captures("u12 subgraph-2:is_circular-true").unwrap();
        assert_eq!((&c["node"], &c["subgraph"], &c["circular"]), ("u12", "2", "true"));
        let c = CIRCUIT_RE.captures("Sp.k1001.s31.c80.pltd_circuit1:n_segments=4:bp=153046").unwrap();
        assert_eq!((&c["circuit"], &c["n_segments"], &c["bp"]), ("1", "4", "153046"));
    }
}
