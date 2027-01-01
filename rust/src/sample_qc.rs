//! The per-sample QC table of `poa run` (qc_basic_stats/sample_qc.py): a pass, flag or fail per
//! organelle assembly by the dataset gate's rules, applied to one sample.
//!
//! - graph (with a GFA): dead-end nodes (flag > 0, fail > 2) and fragment subgraphs, every
//!   subgraph but closed circles near the median depth (flag >= 5, fail >= 10), from gfatk's stats
//!   report (gfatk 0.9.0 as a library, its report parsed as the Python parses `gfatk stats`);
//! - contigs: no circular contig (flag), every contig an unjoined graph segment (flag);
//! - genes: core genes present (flag < 0.80, fail < 0.50);
//! - size: |MAD z| against the genus (with 3 or more in the reference) or the dataset (flag > 4);
//! - both organelles: the share of each aligned to the other by `minimap2 -x asm5` (flag > 0.15,
//!   fail > 0.35; not for a complete plastid). minimap2 runs as a program, when it is on PATH.
//!
//! Frameshifts are reported, not judged: their number, how many at most two DToL assemblies share
//! (the ones most worth checking against the reads), and the genes with that DToL count.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::LazyLock;

use anyhow::{Context, Result, bail};
use regex::Regex;

use crate::data;
use crate::pyfmt::py_lines;
use crate::species::{self, SpeciesFiles};
use crate::unitig_coords::Table;

const CROSS_ORG_FLAG_THRESHOLD: f64 = 0.15;
const CROSS_ORG_FAIL_THRESHOLD: f64 = 0.35;
const SIZE_Z_FLAG_THRESHOLD: f64 = 4.0;
const DEAD_END_FLAG_THRESHOLD: i64 = 0;
const DEAD_END_FAIL_THRESHOLD: i64 = 2;
const FRAGMENTATION_FLAG_THRESHOLD: i64 = 5;
const FRAGMENTATION_FAIL_THRESHOLD: i64 = 10;
const CHROMOSOME_DEPTH_BAND: f64 = 3.0;
const CORE_GENE_FLAG_THRESHOLD: f64 = 0.80;
const CORE_GENE_FAIL_THRESHOLD: f64 = 0.50;
const QC_CORE_GENE_PRESENCE_THRESHOLD: f64 = 0.90;
const UNJOINED_MIN_CONTIGS: i64 = 5;
const MIN_GENUS_N: i64 = 3;
const NEW_FRAMESHIFT_MAX: f64 = 2.0;

const COLUMNS: [&str; 20] = [
    "species",
    "organelle",
    "status",
    "status_reasons",
    "not_assessed",
    "assembly_length",
    "n_contigs",
    "any_circular",
    "pct_unjoined_contigs",
    "n_subgraphs",
    "n_fragment_subgraphs",
    "dead_end_nodes",
    "core_gene_pct",
    "core_genes_missing",
    "size_mad_z",
    "size_reference",
    "cross_organelle_aligned_frac",
    "n_frameshifts",
    "n_new_frameshifts",
    "frameshifted_genes",
];

pub(crate) static HEADER_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^>(\S+).*?length=(\d+).*?nv=(\d+).*?circular=(true|false)").unwrap());
pub(crate) static SUBGRAPH_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Subgraph \d+:").unwrap());
pub(crate) static TOTAL_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Total number of subgraphs:\s*(\d+)").unwrap());
pub(crate) static CIRCULAR_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Circular:\s*(\w+)").unwrap());
pub(crate) static DEAD_END_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Dead-end nodes:\s*(\d+)").unwrap());
pub(crate) static LENGTH_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Total sequence length:\s*(\d+)").unwrap());
pub(crate) static COVERAGE_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"Average coverage of total segments:\s*([\d.eE+-]+)").unwrap());

/// A cell of a QC row, formatted as sample_qc.fmt formats it.
#[derive(Clone, Debug, PartialEq)]
enum Val {
    None,
    Bool(bool),
    Int(i64),
    Float(f64),
    Str(String),
}

impl Val {
    fn fmt(&self) -> String {
        match self {
            Val::None => String::new(),
            Val::Float(x) if x.is_nan() => String::new(),
            Val::Bool(b) => b.to_string(),
            Val::Float(x) => format!("{x:.4}"),
            Val::Int(n) => n.to_string(),
            Val::Str(s) => s.clone(),
        }
    }

    /// sample_qc's `known`: neither None nor NaN.
    fn known(&self) -> bool {
        !matches!(self, Val::None) && !matches!(self, Val::Float(x) if x.is_nan())
    }

    fn num(&self) -> Option<f64> {
        match self {
            Val::Int(n) => Some(*n as f64),
            Val::Float(x) => Some(*x),
            Val::Bool(b) => Some(f64::from(u8::from(*b))),
            _ => None,
        }
    }

    /// Python's truth value.
    fn truthy(&self) -> bool {
        match self {
            Val::None => false,
            Val::Bool(b) => *b,
            Val::Int(n) => *n != 0,
            Val::Float(x) => *x != 0.0,
            Val::Str(s) => !s.is_empty(),
        }
    }
}

/// A QC row: COLUMNS plus the fields build_status reads.
type Row = HashMap<&'static str, Val>;

fn get<'a>(row: &'a Row, k: &str) -> &'a Val {
    row.get(k).unwrap_or(&Val::None)
}

/// One subgraph of gfatk's stats report.
#[derive(Debug, Default, Clone)]
struct Subgraph {
    circular: Option<bool>,
    dead_end_nodes: Option<i64>,
    total_length: Option<i64>,
    avg_coverage: Option<f64>,
}

fn parse_int(s: &str) -> Result<i64> {
    s.parse().with_context(|| format!("gfatk stats: not an integer: {s:?}"))
}

/// parse_gfatk_stats: (the number of subgraphs, each subgraph's metrics).
fn parse_gfatk_stats(text: &str) -> Result<(Option<i64>, Vec<Subgraph>)> {
    let total = TOTAL_RE.captures(text).map(|c| parse_int(&c[1])).transpose()?;
    let mut subgraphs = Vec::new();
    for block in SUBGRAPH_RE.split(text).skip(1) {
        let grab = |re: &Regex| re.captures(block).map(|c| c[1].to_string());
        subgraphs.push(Subgraph {
            circular: grab(&CIRCULAR_RE).map(|x| x.to_lowercase() == "true"),
            dead_end_nodes: grab(&DEAD_END_RE).map(|x| parse_int(&x)).transpose()?,
            total_length: grab(&LENGTH_RE).map(|x| parse_int(&x)).transpose()?,
            avg_coverage: grab(&COVERAGE_RE)
                .map(|x| x.parse::<f64>().with_context(|| format!("gfatk stats: not a number: {x:?}")))
                .transpose()?,
        });
    }
    Ok((total, subgraphs))
}

/// graph_metrics: the gate's graph aggregate (into `row`): total length, worst dead-end count, and
/// the subgraphs that count as fragments (all but closed circles within CHROMOSOME_DEPTH_BAND of
/// the length-weighted median depth: chromosomes of a multichromosomal genome).
fn graph_metrics(n_subgraphs: Option<i64>, subgraphs: &[Subgraph], row: &mut Row) {
    let Some(n) = n_subgraphs else {
        row.insert("parse_status", Val::Str("error".into()));
        return;
    };
    if n == 0 {
        row.insert("parse_status", Val::Str("empty".into()));
        row.insert("n_subgraphs", Val::Int(0));
        return;
    }
    row.insert("parse_status", Val::Str("ok".into()));
    row.insert("n_subgraphs", Val::Int(n));
    row.insert("total_length", Val::Int(subgraphs.iter().map(|s| s.total_length.unwrap_or(0)).sum()));
    row.insert("dead_end_nodes", subgraphs.iter().filter_map(|s| s.dead_end_nodes).max().map_or(Val::None, Val::Int));
    row.insert("n_fragment_subgraphs", Val::None);
    // by depth, ties in report order (a stable sort)
    let mut depth: Vec<&Subgraph> = subgraphs.iter().filter(|s| s.avg_coverage.is_some() && s.total_length.is_some()).collect();
    depth.sort_by(|a, b| a.avg_coverage.partial_cmp(&b.avg_coverage).unwrap_or(std::cmp::Ordering::Equal));
    if let Some(last) = depth.last() {
        let half = depth.iter().map(|s| s.total_length.unwrap()).sum::<i64>() as f64 / 2.0;
        let (mut cum, mut reference) = (0i64, last.avg_coverage.unwrap());
        for s in &depth {
            cum += s.total_length.unwrap();
            if cum as f64 >= half {
                reference = s.avg_coverage.unwrap();
                break;
            }
        }
        let chromosomes = subgraphs
            .iter()
            .filter(|s| {
                s.circular == Some(true)
                    && s.avg_coverage.is_some_and(|c| reference / CHROMOSOME_DEPTH_BAND <= c && c <= reference * CHROMOSOME_DEPTH_BAND)
            })
            .count();
        row.insert("n_fragment_subgraphs", Val::Int(subgraphs.len() as i64 - chromosomes as i64));
    }
}

/// `gfatk stats GFA`'s report through gfatk's library (an error where the program would fail).
pub(crate) fn gfatk_report(gfa: &Path) -> Result<String> {
    if gfa.extension().is_none_or(|e| e != "gfa") {
        bail!("{}: Input is not a GFA.", gfa.display());
    }
    let g = gfatk::Gfa::new(gfatk::Input::open(gfa)?)?;
    let stats = gfatk::stats::Stats::new(&g)?;
    let mut out = Vec::new();
    stats.write_report(&g, &mut out)?;
    Ok(String::from_utf8(out)?)
}

/// gfa_stats: the graph fields of a row; parse_status "error" where gfatk fails.
fn gfa_stats(gfa: &Path, row: &mut Row) -> Result<()> {
    match gfatk_report(gfa) {
        Ok(text) => {
            let (n, subgraphs) = parse_gfatk_stats(&text)?;
            graph_metrics(n, &subgraphs, row);
        }
        Err(_) => {
            row.insert("parse_status", Val::Str("error".into()));
        }
    }
    Ok(())
}

/// contig_metrics: contig count, circularity and unjoined segments from oatk-style headers
/// (length= nv= circular=), the sequence length counted.
struct ContigMetrics {
    n_contigs: i64,
    assembly_length: i64,
    any_circular: Val,
    pct_unjoined_contigs: Val,
    unjoined: bool,
}

fn contig_metrics(fasta: &Path) -> Result<ContigMetrics> {
    let text = fs::read_to_string(fasta).with_context(|| format!("reading {}", fasta.display()))?;
    // (nv, circular) where the header has them, and the length
    let mut contigs: Vec<(Option<(i64, bool)>, i64)> = Vec::new();
    for line in py_lines(&text) {
        if line.starts_with('>') {
            let fields = HEADER_RE.captures(line).map(|c| Ok::<_, anyhow::Error>((parse_int(&c[3])?, &c[4] == "true"))).transpose()?;
            contigs.push((fields, 0));
        } else if let Some(c) = contigs.last_mut() {
            c.1 += line.trim().chars().count() as i64;
        }
    }
    let n = contigs.len() as i64;
    let known: Vec<(i64, bool)> = contigs.iter().filter_map(|c| c.0).collect();
    let all_known = !known.is_empty() && known.len() as i64 == n;
    let unjoined = known.iter().filter(|(nv, circ)| *nv == 1 && !circ).count() as i64;
    Ok(ContigMetrics {
        n_contigs: n,
        assembly_length: contigs.iter().map(|c| c.1).sum(),
        any_circular: if all_known { Val::Bool(known.iter().any(|c| c.1)) } else { Val::None },
        pct_unjoined_contigs: if all_known { Val::Float(unjoined as f64 / n as f64) } else { Val::None },
        unjoined: all_known && n >= UNJOINED_MIN_CONTIGS && unjoined == n,
    })
}

/// The core genes of each organelle (reference/core_genes.tsv).
fn load_core_genes(path: &Path) -> Result<HashMap<String, HashSet<String>>> {
    let t = Table::read(path)?;
    let mut core: HashMap<String, HashSet<String>> = HashMap::new();
    for r in &t.rows {
        core.entry(t.req(r, "organelle")?.to_string()).or_default().insert(t.req(r, "gene")?.to_string());
    }
    Ok(core)
}

/// (n, median, mad) of assembly length by (organelle, genus; `*` for the whole dataset).
type SizeRef = HashMap<(String, String), (i64, f64, f64)>;

fn load_size_reference(path: &Path) -> Result<SizeRef> {
    let t = Table::read(path)?;
    let mut out = HashMap::new();
    let num = |s: &str| s.trim().parse::<f64>().with_context(|| format!("{}: not a number: {s:?}", path.display()));
    for r in &t.rows {
        out.insert(
            (t.req(r, "organelle")?.to_string(), t.req(r, "genus")?.to_string()),
            (t.int(r, "n")?, num(t.req(r, "median")?)?, num(t.req(r, "mad")?)?),
        );
    }
    Ok(out)
}

/// core_gene_completeness: the share of the core genes present (ccmFn1/ccmFn2 count as ccmFn),
/// and the missing ones, sorted.
fn core_gene_completeness(present: &HashSet<String>, core: &HashSet<String>) -> (Val, Vec<String>) {
    if core.is_empty() {
        return (Val::None, Vec::new());
    }
    let present: HashSet<&str> = present.iter().map(|g| if g == "ccmFn1" || g == "ccmFn2" { "ccmFn" } else { g.as_str() }).collect();
    let mut missing: Vec<String> = core.iter().filter(|g| !present.contains(g.as_str())).cloned().collect();
    missing.sort();
    (Val::Float((core.len() - missing.len()) as f64 / core.len() as f64), missing)
}

/// size_z: the assembly length's MAD z against the genus (with MIN_GENUS_N or more) or the dataset.
fn size_z(length: &Val, organelle: &str, genus: Option<&str>, reference: &SizeRef) -> (Val, String) {
    let Some(length) = length.num().filter(|&l| l != 0.0) else { return (Val::None, String::new()) };
    let overall = reference.get(&(organelle.to_string(), "*".to_string())).copied();
    let (mut entry, mut basis) = (overall, "dataset".to_string());
    if let Some(g) = genus.filter(|g| !g.is_empty()).and_then(|g| reference.get(&(organelle.to_string(), g.to_string())))
        && g.0 >= MIN_GENUS_N
    {
        basis = format!("genus {} (n={})", genus.unwrap(), g.0);
        entry = Some(if g.2 == 0.0 { (g.0, g.1, overall.map_or(f64::NAN, |o| o.2)) } else { *g });
    }
    match entry {
        Some((_, median, mad)) if mad != 0.0 => (Val::Float((length - median) / (1.4826 * mad)), basis),
        _ => (Val::Float(0.0), basis),
    }
}

pub(crate) fn merged_aligned_length(intervals: HashMap<String, Vec<(i64, i64)>>) -> i64 {
    let mut total = 0;
    for (_, mut spans) in intervals {
        spans.sort();
        let (mut cs, mut ce) = spans[0];
        for &(s, e) in &spans[1..] {
            if s <= ce {
                ce = ce.max(e);
            } else {
                total += ce - cs;
                (cs, ce) = (s, e);
            }
        }
        total += ce - cs;
    }
    total
}

/// shutil.which: the first executable of that name on PATH.
pub fn which(name: &str) -> Option<PathBuf> {
    use std::os::unix::fs::PermissionsExt;
    std::env::var_os("PATH")?
        .to_str()?
        .split(':')
        .map(|d| Path::new(if d.is_empty() { "." } else { d }).join(name))
        .find(|p| fs::metadata(p).is_ok_and(|m| m.is_file() && m.permissions().mode() & 0o111 != 0))
}

/// cross_organelle: (the share of the mito assembly aligned to the plastid, the share of the
/// plastid aligned to the mito) by `minimap2 -x asm5` with the mito as reference, overlapping
/// blocks merged per sequence; none if minimap2 fails.
fn cross_organelle(mito: &Path, pltd: &Path, minimap2: &Path) -> Result<Option<(f64, f64)>> {
    let out = Command::new(minimap2).args(["-x", "asm5"]).arg(mito).arg(pltd).output()?;
    if !out.status.success() {
        return Ok(None);
    }
    let text = String::from_utf8_lossy(&out.stdout);
    let (mut query, mut target): (HashMap<String, Vec<(i64, i64)>>, HashMap<String, Vec<(i64, i64)>>) = Default::default();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 12 {
            continue;
        }
        query.entry(f[0].to_string()).or_default().push((parse_int(f[2])?, parse_int(f[3])?));
        target.entry(f[5].to_string()).or_default().push((parse_int(f[7])?, parse_int(f[8])?));
    }
    let (mito_len, pltd_len) = (contig_metrics(mito)?.assembly_length, contig_metrics(pltd)?.assembly_length);
    let (m, p) = (merged_aligned_length(target), merged_aligned_length(query));
    let frac = |a: i64, n: i64| if n != 0 { a as f64 / n as f64 } else { 0.0 };
    Ok(Some((frac(m, mito_len), frac(p, pltd_len))))
}

/// build_status: the dataset gate's status rules, a missing GFA leaving the graph unassessed.
fn build_status(row: &Row) -> (String, String) {
    let (mut fail, mut flag): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    if get(row, "parse_status") == &Val::Str("empty".into()) {
        fail.push("empty_assembly".into());
    } else {
        let den = get(row, "dead_end_nodes");
        if den.known() {
            let d = den.num().unwrap();
            if d > DEAD_END_FAIL_THRESHOLD as f64 {
                fail.push("dead_end_nodes>2".into());
            } else if d > DEAD_END_FLAG_THRESHOLD as f64 {
                flag.push("dead_end_nodes>0".into());
            }
        }
        let mut n_sub = get(row, "n_fragment_subgraphs");
        if !n_sub.known() {
            n_sub = get(row, "n_subgraphs");
        }
        if n_sub.known() {
            let n = n_sub.num().unwrap();
            if n >= FRAGMENTATION_FAIL_THRESHOLD as f64 {
                fail.push(format!("fragmented(n_fragment_subgraphs>={FRAGMENTATION_FAIL_THRESHOLD})"));
            } else if n >= FRAGMENTATION_FLAG_THRESHOLD as f64 {
                flag.push(format!("fragmented(n_fragment_subgraphs>={FRAGMENTATION_FLAG_THRESHOLD})"));
            }
        }
        let circ = get(row, "any_circular");
        if circ.known() && !circ.truthy() {
            flag.push("non_circular".into());
        }
        let z = get(row, "size_mad_z");
        if z.known() && z.num().unwrap().abs() > SIZE_Z_FLAG_THRESHOLD {
            flag.push("size_outlier(|z|>4)".into());
        }
        let cgp = get(row, "core_gene_pct");
        if cgp.known() {
            let c = cgp.num().unwrap();
            if c < CORE_GENE_FAIL_THRESHOLD {
                fail.push("core_gene_pct<0.50".into());
            } else if c < CORE_GENE_FLAG_THRESHOLD {
                flag.push("core_gene_pct<0.80".into());
            }
        }
        if get(row, "unjoined").truthy() {
            flag.push("no_resolved_ctg_fasta(unjoined)".into());
        } else if get(row, "has_ctg_fasta") == &Val::Bool(false) {
            flag.push("no_resolved_ctg_fasta".into());
        }
        let cof = get(row, "cross_organelle_aligned_frac");
        let complete_plastid = get(row, "organelle") == &Val::Str("pltd".into())
            && circ.truthy()
            && cgp.known()
            && cgp.num().unwrap() >= QC_CORE_GENE_PRESENCE_THRESHOLD;
        if cof.known() && !complete_plastid {
            let c = cof.num().unwrap();
            if c > CROSS_ORG_FAIL_THRESHOLD {
                fail.push("high_cross_organelle_alignment(>35%)".into());
            } else if c > CROSS_ORG_FLAG_THRESHOLD {
                flag.push("elevated_cross_organelle_alignment(>15%)".into());
            }
        }
    }
    if !fail.is_empty() {
        fail.extend(flag);
        return ("fail".into(), fail.join(";"));
    }
    if !flag.is_empty() {
        return ("flag".into(), flag.join(";"));
    }
    ("pass".into(), String::new())
}

/// What assess needs beyond the assembly's own files.
struct Refs<'a> {
    core: &'a HashMap<String, HashSet<String>>,
    size_ref: &'a SizeRef,
}

/// assess: one organelle assembly's row.
fn assess(f: &SpeciesFiles, organelle: &str, genes: Option<&HashSet<String>>, genus: Option<&str>, cross: Option<f64>, cx: &Refs) -> Result<Row> {
    let mut row: Row = HashMap::new();
    row.insert("species", Val::Str(f.species.clone()));
    row.insert("organelle", Val::Str(organelle.to_string()));
    row.insert("cross_organelle_aligned_frac", cross.map_or(Val::None, Val::Float));
    let mut not_assessed: Vec<&str> = Vec::new();
    match &f.gfa {
        None => not_assessed.push("graph(no GFA)"),
        Some(gfa) => {
            gfa_stats(gfa, &mut row)?;
            if get(&row, "parse_status") == &Val::Str("error".into()) {
                not_assessed.push("graph(gfatk stats failed)");
            }
        }
    }
    let length = if let Some(ctg) = &f.ctg_fasta {
        let m = contig_metrics(ctg)?;
        row.insert("n_contigs", Val::Int(m.n_contigs));
        row.insert("assembly_length", Val::Int(m.assembly_length));
        row.insert("any_circular", m.any_circular);
        row.insert("pct_unjoined_contigs", m.pct_unjoined_contigs);
        row.insert("unjoined", Val::Bool(m.unjoined));
        row.insert("has_ctg_fasta", Val::Bool(!m.unjoined));
        if m.unjoined { get(&row, "total_length").clone() } else { Val::Int(m.assembly_length) }
    } else {
        row.insert("has_ctg_fasta", Val::Bool(false));
        get(&row, "total_length").clone()
    };
    match genes {
        None => not_assessed.push("core_genes(no gene calls)"),
        Some(present) => {
            let none = HashSet::new();
            let (pct, missing) = core_gene_completeness(present, cx.core.get(organelle).unwrap_or(&none));
            row.insert("core_gene_pct", pct);
            row.insert("core_genes_missing", Val::Str(missing.join(",")));
        }
    }
    let (z, basis) = size_z(&length, organelle, genus, cx.size_ref);
    row.insert("size_mad_z", z);
    row.insert("size_reference", Val::Str(basis));
    if cross.is_none() {
        not_assessed.push("cross_organelle(needs both organelles)");
    }
    row.insert("not_assessed", Val::Str(not_assessed.join(";")));
    let (status, reasons) = build_status(&row);
    row.insert("status", Val::Str(status));
    row.insert("status_reasons", Val::Str(reasons));
    Ok(row)
}

/// One frameshift: species, organelle, gene, and how many DToL assemblies share it (none if the
/// table has no such column or the cell isn't a number).
type Shift = (String, String, String, Option<f64>);

fn load_shifts(paths: &[PathBuf]) -> Result<Option<Vec<Shift>>> {
    let mut out = Vec::new();
    let mut any = false;
    for p in paths.iter().filter(|p| p.exists()) {
        any = true;
        let t = Table::read(p)?;
        for r in &t.rows {
            let cell = |c: &str| t.get(r, c).unwrap_or("").to_string();
            let seen = t.get(r, "dtol_assemblies").and_then(|s| s.trim().parse::<f64>().ok());
            out.push((cell("species"), cell("organelle"), cell("gene"), seen));
        }
    }
    Ok(any.then_some(out))
}

/// sample_qc: analysis/qc_basic_stats/results/sample_qc.tsv, a row per organelle assembly of the
/// data root `root`. `gene_calls`: the calls core genes are counted from (default
/// analysis/denovo_annotation/results/gene_calls.tsv); `genus`: for the size check (default the
/// first word of each species name).
///
/// # Errors
/// No assembly under the data root, or an unreadable or malformed input.
pub fn sample_qc(root: &Path, organelles: &[String], gene_calls: Option<&Path>, genus: Option<&str>) -> Result<()> {
    let analysis = root.join("analysis");
    let default_calls = analysis.join("denovo_annotation/results/gene_calls.tsv");
    let calls_path = gene_calls.unwrap_or(&default_calls);
    // species -> organelle -> genes called
    let calls: Option<HashMap<(String, String), HashSet<String>>> = if calls_path.exists() {
        let t = Table::read(calls_path)?;
        let mut m: HashMap<(String, String), HashSet<String>> = HashMap::new();
        for r in &t.rows {
            m.entry((t.req(r, "species")?.to_string(), t.req(r, "organelle")?.to_string())).or_default().insert(t.req(r, "gene")?.to_string());
        }
        Some(m)
    } else {
        eprintln!("[warn] sample_qc: no {} - core genes not assessed", calls_path.display());
        None
    };
    let reference = data::pipeline_dir()?.join("qc_basic_stats/reference");
    let core = load_core_genes(&reference.join("core_genes.tsv"))?;
    let size_ref = load_size_reference(&reference.join("size_reference.tsv"))?;
    let shifts = load_shifts(&[analysis.join("editing/results/frameshifts.tsv"), analysis.join("trans_splicing/results/reconstructed_frameshifts.tsv")])?;
    let minimap2 = which("minimap2");

    let mut found: Vec<(&str, Vec<SpeciesFiles>)> = Vec::new();
    for o in organelles {
        if root.join("data").join(species::data_dir(o)).is_dir() {
            let mut v: Vec<SpeciesFiles> = species::discover_all(root, o)?.into_iter().filter(|r| r.ctg_fasta.is_some() || r.gfa.is_some()).collect();
            v.sort_by(|a, b| a.species.cmp(&b.species));
            found.push((o.as_str(), v));
        }
    }
    let of = |o: &str| found.iter().find(|(x, _)| *x == o).map(|(_, v)| v);
    let mut cross: HashMap<(String, &str), f64> = HashMap::new();
    if let (Some(mito), Some(pltd)) = (of("mito"), of("pltd")) {
        for m in mito {
            let Some(p) = pltd.iter().find(|p| p.species == m.species) else { continue };
            let (Some(mf), Some(pf), Some(mm2)) = (&m.ctg_fasta, &p.ctg_fasta, &minimap2) else { continue };
            // the dataset gate only aligns resolved assemblies
            if contig_metrics(mf)?.unjoined || contig_metrics(pf)?.unjoined {
                continue;
            }
            if let Some((fm, fp)) = cross_organelle(mf, pf, mm2)? {
                cross.insert((m.species.clone(), "mito"), fm);
                cross.insert((m.species.clone(), "pltd"), fp);
            }
        }
    }

    let cx = Refs { core: &core, size_ref: &size_ref };
    let mut out = COLUMNS.join("\t") + "\n";
    let mut n = 0;
    let empty = HashSet::new();
    for (organelle, assemblies) in &found {
        for f in assemblies {
            let genes = calls.as_ref().map(|c| c.get(&(f.species.clone(), organelle.to_string())).unwrap_or(&empty));
            let g = genus.filter(|g| !g.is_empty()).map(str::to_string).unwrap_or_else(|| f.species.split('_').next().unwrap_or("").to_string());
            let mut row = assess(f, organelle, genes, Some(&g), cross.get(&(f.species.clone(), *organelle)).copied(), &cx)?;
            if let Some(shifts) = &shifts {
                let mut fs: Vec<&Shift> = shifts.iter().filter(|s| s.0 == f.species && s.1 == *organelle).collect();
                row.insert("n_frameshifts", Val::Int(fs.len() as i64));
                row.insert("n_new_frameshifts", Val::Int(fs.iter().filter(|s| s.3.unwrap_or(0.0) <= NEW_FRAMESHIFT_MAX).count() as i64));
                fs.sort_by(|a, b| a.2.cmp(&b.2));
                let genes: Vec<String> =
                    fs.iter().map(|s| format!("{}:{}", s.2, s.3.map_or(String::new(), |x| (x.trunc() as i64).to_string()))).collect();
                row.insert("frameshifted_genes", Val::Str(genes.join(",")));
            }
            let status = get(&row, "status").fmt();
            let reasons = get(&row, "status_reasons").fmt();
            let na = get(&row, "not_assessed").fmt();
            eprintln!(
                "[info] sample_qc: {} {organelle}: {status}{}{}",
                f.species,
                if reasons.is_empty() { String::new() } else { format!(" ({reasons})") },
                if na.is_empty() { String::new() } else { format!("; not assessed: {na}") }
            );
            let cells: Vec<String> = COLUMNS.iter().map(|c| get(&row, c).fmt()).collect();
            out.push_str(&(cells.join("\t") + "\n"));
            n += 1;
        }
    }
    if n == 0 {
        bail!("sample_qc: no assemblies under {}", root.join("data").display());
    }
    let path = analysis.join("qc_basic_stats/results/sample_qc.tsv");
    fs::create_dir_all(path.parent().unwrap())?;
    fs::write(&path, out).with_context(|| format!("writing {}", path.display()))?;
    eprintln!("[info] sample_qc: {n} rows -> {}", path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn report_parsed_as_the_python() {
        let text = "Subgraph 1:\n\tNumber of nodes/segments: 3\n\tCircular: true\n\tDead-end nodes: 0\n\n\tSegment ID's:\n\tu1, u2\n\n\tTotal sequence length:\t1000\n\tAverage coverage of total segments:\t50.5\nSubgraph 2:\n\tCircular: false\n\tDead-end nodes: 2\n\tTotal sequence length:\t100\n\tAverage coverage of total segments:\t5\nTotal number of subgraphs: 2\n";
        let (n, subs) = parse_gfatk_stats(text).unwrap();
        assert_eq!(n, Some(2));
        assert_eq!(subs.len(), 2);
        assert_eq!((subs[0].circular, subs[0].total_length, subs[0].avg_coverage), (Some(true), Some(1000), Some(50.5)));
        let mut row = Row::new();
        graph_metrics(n, &subs, &mut row);
        // the median depth is 50.5; the circle within 3x of it is a chromosome, the rest fragments
        assert_eq!(row["n_fragment_subgraphs"], Val::Int(1));
        assert_eq!(row["dead_end_nodes"], Val::Int(2));
        assert_eq!(row["total_length"], Val::Int(1100));
    }

    #[test]
    fn cells_and_status_as_the_python() {
        assert_eq!(Val::Float(0.123456).fmt(), "0.1235");
        assert_eq!(Val::Float(f64::NAN).fmt(), "");
        assert_eq!(Val::Bool(true).fmt(), "true");
        let mut row = Row::new();
        row.insert("organelle", Val::Str("mito".into()));
        row.insert("dead_end_nodes", Val::Int(1));
        row.insert("core_gene_pct", Val::Float(0.4));
        row.insert("any_circular", Val::Bool(false));
        assert_eq!(build_status(&row), ("fail".into(), "core_gene_pct<0.50;dead_end_nodes>0;non_circular".into()));
    }
}
