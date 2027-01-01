//! The dataset QC of the Python poa (qc_basic_stats/src/01-05): per-subgraph graph statistics,
//! per-contig statistics, the gene matrix, the core-gene sets and the pass/flag/fail table, for
//! every species under ROOT/data, written to ROOT/analysis/qc_basic_stats/results as the Python
//! writes them, byte for byte.
//!
//! gfatk (0.9.0) is the library rather than the program; GC% is counted here as `seqkit fx2tab
//! -g` counts it (G+C over A+C+G+T+U, either case, two decimals), and the unitig FASTA of a run
//! with a graph but no contigs written as `gfatools gfa2fa` writes it. minimap2 is the one
//! program run (qc-summary's cross-organelle check).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::LazyLock;
use std::time::{Duration, Instant};

use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use regex::Regex;

use super::Scope;
use super::table::{self, Dtype, Table, V};
use crate::frame::{Frame, Kind};
use crate::sample_qc::{
    COVERAGE_RE, CIRCULAR_RE, DEAD_END_RE, HEADER_RE, LENGTH_RE, SUBGRAPH_RE, TOTAL_RE, gfatk_report, merged_aligned_length,
    which,
};
use crate::species::{self, data_dir};
use crate::tsv;

const KEY: [&str; 2] = ["species", "organelle"];

const GFA_COLS: [&str; 12] = [
    "species",
    "organelle",
    "subgraph_id",
    "n_subgraphs",
    "n_nodes",
    "n_edges",
    "circular",
    "dead_end_nodes",
    "total_length",
    "gc_content",
    "avg_coverage",
    "parse_status",
];
const CONTIG_COLS: [&str; 8] = ["species", "organelle", "contig_id", "length", "nv", "circular", "gc_pct", "contig_source"];
const GM_COLS: [&str; 7] = ["species", "organelle", "gene", "n_hits", "max_score", "total_aligned_length", "n_contigs"];
const CORE_COLS: [&str; 6] =
    ["gene", "pct_present", "pct_single_copy", "n_species_present", "n_species_single_copy", "n_eligible_species"];
const QC_COLS: [&str; 16] = [
    "species",
    "organelle",
    "has_gfa",
    "has_ctg_fasta",
    "n_subgraphs",
    "any_circular",
    "dead_end_nodes",
    "total_length",
    "size_mad_z",
    "core_gene_pct",
    "n_contigs",
    "pct_unjoined_contigs",
    "cross_organelle_aligned_frac",
    "status",
    "status_reasons",
    "n_fragment_subgraphs",
];

const CROSS_ORG_FLAG_THRESHOLD: f64 = 0.15;
const CROSS_ORG_FAIL_THRESHOLD: f64 = 0.35;
const SIZE_Z_FLAG_THRESHOLD: f64 = 4.0;
const DEAD_END_FLAG_THRESHOLD: f64 = 0.0;
const DEAD_END_FAIL_THRESHOLD: f64 = 2.0;
const FRAGMENTATION_FLAG_THRESHOLD: f64 = 5.0;
const FRAGMENTATION_FAIL_THRESHOLD: f64 = 10.0;
const CHROMOSOME_DEPTH_BAND: f64 = 3.0;
const CORE_GENE_FLAG_THRESHOLD: f64 = 0.80;
const CORE_GENE_FAIL_THRESHOLD: f64 = 0.50;
const QC_CORE_GENE_PRESENCE_THRESHOLD: f64 = 0.90;
const UNJOINED_MIN_CONTIGS: f64 = 5.0;
const UNJOINED_PCT_THRESHOLD: f64 = 1.0;
/// run_asm5's limit on one minimap2 run
const MINIMAP2_TIMEOUT: Duration = Duration::from_secs(120);

static NODES_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Number of nodes/segments:\s*(\d+)").unwrap());
static EDGES_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Number of edges/links:\s*(\d+)").unwrap());
static GC_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"GC content of total sequence:\s*([\d.eE+-]+)").unwrap());

fn nan() -> V {
    V::Float(f64::NAN)
}

fn key(species: &str, organelle: &str) -> Vec<String> {
    vec![species.to_string(), organelle.to_string()]
}

// ---------------------------------------------------------------- 01 gfa_stats

/// rows_for_species: one row per subgraph of the run's graph, as `gfatk stats` reports them (as
/// text), or one row saying why there are none.
fn gfa_rows(species: &str, organelle: &str, gfa: Option<&Path>) -> Vec<Vec<V>> {
    let one = |n_subgraphs: V, status: &str| {
        let mut r = vec![V::str(species), V::str(organelle), V::Na, n_subgraphs];
        r.extend(std::iter::repeat_n(V::Na, 7));
        r.push(V::str(status));
        vec![r]
    };
    let Some(gfa) = gfa else { return one(V::Na, "missing_gfa") };
    let Ok(text) = gfatk_report(gfa) else { return one(V::Na, "gfatk_error") };
    let Some(n) = TOTAL_RE.captures(&text).and_then(|c| c[1].parse::<i64>().ok()) else {
        return one(V::Na, "gfatk_error");
    };
    if n == 0 {
        return one(V::Int(0), "empty");
    }
    SUBGRAPH_RE
        .split(&text)
        .skip(1)
        .enumerate()
        .map(|(i, block)| {
            let grab = |re: &Regex| V::opt_str(re.captures(block).map(|c| c[1].to_string()));
            vec![
                V::str(species),
                V::str(organelle),
                V::Int(i as i64 + 1),
                V::Int(n),
                grab(&NODES_RE),
                grab(&EDGES_RE),
                grab(&CIRCULAR_RE),
                grab(&DEAD_END_RE),
                grab(&LENGTH_RE),
                grab(&GC_RE),
                grab(&COVERAGE_RE),
                V::str("ok"),
            ]
        })
        .collect()
}

/// 01_gfa_stats.py: results/gfa_stats.tsv, the species whose graph changed (or all, --force)
/// recomputed.
pub fn gfa_stats(s: &Scope) -> Result<()> {
    let out = s.results().join("gfa_stats.tsv");
    let (existing, keys) = table::load_existing(&out, &KEY)?;
    let mut todo = Vec::new();
    let mut skipped = 0;
    for &o in &s.organelles {
        let data = s.root.join("data").join(data_dir(o));
        for (name, f) in species::discover_dirs(&s.root, o, s.species.as_ref())? {
            let gfa = f.and_then(|f| f.gfa);
            let input = gfa.clone().unwrap_or_else(|| data.join(&name));
            if table::needs_recompute(&key(&name, o), &keys, &out, &input, s.force) {
                todo.push((name, o, gfa));
            } else {
                skipped += 1;
            }
        }
    }
    let rows: Vec<Vec<V>> =
        todo.par_iter().map(|(sp, o, gfa)| gfa_rows(sp, o, gfa.as_deref())).collect::<Vec<_>>().concat();
    let merged = table::merge_rows(&existing, rows, &KEY, &GFA_COLS);
    table::write_atomic(&out, &merged.to_csv(true))?;
    eprintln!(
        "[info] gfa_stats: computed={} skipped={skipped} total_rows={} -> {}",
        todo.len(),
        merged.rows.len(),
        out.display()
    );
    Ok(())
}

// ---------------------------------------------------------------- 02 contig_stats

/// A sequence's GC% as `seqkit fx2tab -g` reports it, read back as Python's float() reads it:
/// G+C over A+C+G+T+U (either case), to two decimals; NaN with none of those bases.
fn seqkit_gc(seq: &[u8]) -> f64 {
    let (mut gc, mut n) = (0u64, 0u64);
    for &b in seq {
        match b {
            b'G' | b'C' | b'g' | b'c' => {
                gc += 1;
                n += 1;
            }
            b'A' | b'T' | b'U' | b'a' | b't' | b'u' => n += 1,
            _ => {}
        }
    }
    if n == 0 {
        return f64::NAN;
    }
    format!("{:.2}", gc as f64 / n as f64 * 100.0).parse().expect("a number")
}

/// The contigs of a FASTA as 02_contig_stats.py reads them: by contig ID (in first-seen order,
/// the last record's values for a repeated ID), the oatk header's length, nv and circular (None
/// where the header lacks them), and seqkit's GC% of the last record of that ID.
fn read_contigs(path: &Path) -> Result<Vec<(String, [V; 3], V)>> {
    let text = fs::read(path).with_context(|| format!("reading {}", path.display()))?;
    let text = String::from_utf8_lossy(&text);
    let mut order: Vec<String> = Vec::new();
    let mut attrs: HashMap<String, [V; 3]> = HashMap::new();
    let mut gc: HashMap<String, f64> = HashMap::new();
    let mut current: Option<(String, Vec<u8>)> = None;
    let finish = |cur: Option<(String, Vec<u8>)>, gc: &mut HashMap<String, f64>| {
        if let Some((id, seq)) = cur {
            gc.insert(id, seqkit_gc(&seq));
        }
    };
    for line in text.split_inclusive('\n') {
        let line = line.strip_suffix('\n').unwrap_or(line);
        let line = line.strip_suffix('\r').unwrap_or(line);
        if let Some(h) = line.strip_prefix('>') {
            let id = h.split_whitespace().next().unwrap_or("").to_string();
            let a = match HEADER_RE.captures(line) {
                Some(c) => [
                    c[2].parse().map_or(V::Na, V::Int),
                    c[3].parse().map_or(V::Na, V::Int),
                    V::str(&c[4]),
                ],
                None => [V::Na, V::Na, V::Na],
            };
            let cid = HEADER_RE.captures(line).map_or(id.clone(), |c| c[1].to_string());
            if !attrs.contains_key(&cid) {
                order.push(cid.clone());
            }
            attrs.insert(cid, a);
            finish(current.take(), &mut gc);
            current = Some((id, Vec::new()));
        } else if let Some((_, seq)) = current.as_mut() {
            seq.extend(line.bytes().filter(|b| !b.is_ascii_whitespace()));
        }
    }
    finish(current.take(), &mut gc);
    Ok(order
        .into_iter()
        .map(|cid| {
            let a = attrs.remove(&cid).expect("seen");
            let g = gc.get(&cid).map_or(V::Na, |&x| V::Float(x));
            (cid, a, g)
        })
        .collect())
}

/// gfa_fallback_fasta: the graph's segments as `gfatools gfa2fa` writes them (file order, 60
/// bases a line) in qc_basic_stats/work; None if that fails or writes nothing (gfatools fails on
/// a segment without a sequence).
fn gfa_fallback(work: &Path, gfa: &Path, species: &str, organelle: &str) -> Option<PathBuf> {
    fs::create_dir_all(work).ok()?;
    let out = work.join(format!("{species}.{organelle}.gfa_fallback.fasta"));
    let text = fs::read(gfa).ok()?;
    let mut fa = Vec::new();
    let mut ok = true;
    for line in text.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        if f[0] != b"S" {
            continue;
        }
        if f.len() < 3 || f[2] == b"*" {
            ok = false;
            break;
        }
        fa.push(b'>');
        fa.extend_from_slice(f[1]);
        fa.push(b'\n');
        for chunk in f[2].chunks(60) {
            fa.extend_from_slice(chunk);
            fa.push(b'\n');
        }
    }
    if !ok {
        fa.clear();
    }
    fs::write(&out, &fa).ok()?;
    (!fa.is_empty()).then_some(out)
}

/// rows_for_species: one row per contig of the run's contig FASTA (or of its graph's unitigs,
/// without one), or one row saying there is no assembly.
fn contig_rows(work: &Path, species: &str, organelle: &str, ctg_fasta: Option<&Path>, gfa: Option<&Path>) -> Result<Vec<Vec<V>>> {
    let none = || {
        let mut r = vec![V::str(species), V::str(organelle)];
        r.extend(std::iter::repeat_n(V::Na, 5));
        r.push(V::str("no_assembly"));
        vec![r]
    };
    let (fasta, source) = match (ctg_fasta, gfa) {
        (Some(f), _) => (f.to_path_buf(), "ctg_fasta"),
        (None, Some(g)) => match gfa_fallback(work, g, species, organelle) {
            Some(f) => (f, "gfa_fallback"),
            None => return Ok(none()),
        },
        (None, None) => return Ok(none()),
    };
    let contigs = read_contigs(&fasta)?;
    if contigs.is_empty() {
        return Ok(none());
    }
    Ok(contigs
        .into_iter()
        .map(|(cid, [length, nv, circular], gc)| {
            vec![V::str(species), V::str(organelle), V::Str(cid), length, nv, circular, gc, V::str(source)]
        })
        .collect())
}

/// 02_contig_stats.py: results/contig_stats.tsv.
pub fn contig_stats(s: &Scope) -> Result<()> {
    let out = s.results().join("contig_stats.tsv");
    let work = s.root.join("analysis/qc_basic_stats/work");
    let (existing, keys) = table::load_existing(&out, &KEY)?;
    let mut todo = Vec::new();
    let mut skipped = 0;
    for &o in &s.organelles {
        let data = s.root.join("data").join(data_dir(o));
        for (name, f) in species::discover_dirs(&s.root, o, s.species.as_ref())? {
            let (fasta, gfa) = f.map_or((None, None), |f| (f.ctg_fasta, f.gfa));
            let input = fasta.clone().or_else(|| gfa.clone()).unwrap_or_else(|| data.join(&name));
            if table::needs_recompute(&key(&name, o), &keys, &out, &input, s.force) {
                todo.push((name, o, fasta, gfa));
            } else {
                skipped += 1;
            }
        }
    }
    let rows: Vec<Vec<V>> = todo
        .par_iter()
        .map(|(sp, o, fasta, gfa)| contig_rows(&work, sp, o, fasta.as_deref(), gfa.as_deref()))
        .collect::<Result<Vec<_>>>()?
        .concat();
    let merged = table::merge_rows(&existing, rows, &KEY, &CONTIG_COLS);
    table::write_atomic(&out, &merged.to_csv(true))?;
    eprintln!(
        "[info] contig_stats: computed={} skipped={skipped} total_rows={} -> {}",
        todo.len(),
        merged.rows.len(),
        out.display()
    );
    Ok(())
}

// ---------------------------------------------------------------- 03 gene_matrix

/// A column of numbers as pandas' read_csv types it: int64 or float64 (NaN for missing).
enum Num {
    Int(Vec<i64>),
    Float(Vec<f64>),
}

impl Num {
    fn from_cells(cells: &[Option<&str>], what: &str) -> Result<Num> {
        let kind = Kind::infer(cells.iter().copied());
        match kind {
            Kind::Int => Ok(Num::Int(cells.iter().map(|c| c.and_then(|t| t.trim().parse().ok()).unwrap_or(0)).collect())),
            Kind::Float => Ok(Num::Float(
                cells.iter().map(|c| c.and_then(crate::pyfmt::pandas_float).unwrap_or(f64::NAN)).collect(),
            )),
            _ => bail!("{what}: not a column of numbers"),
        }
    }

    fn get(&self, i: usize) -> f64 {
        match self {
            Num::Int(v) => v[i] as f64,
            Num::Float(v) => v[i],
        }
    }
}

/// The ctg.bed as `pd.read_csv(path, sep="\t", comment="#", names=BED_COLS)` reads it: each line
/// cut at its first '#', blank lines left out, six text cells (missing where pandas reads NaN).
fn read_bed(path: &Path) -> Result<Vec<Vec<Option<String>>>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut rows = Vec::new();
    for line in text.lines() {
        let line = line.split('#').next().unwrap_or("");
        if line.is_empty() {
            continue;
        }
        let mut cells: Vec<Option<String>> = line.split('\t').map(|c| tsv::cell(c.to_string())).collect();
        if cells.len() > 6 {
            bail!("{}: more than six columns", path.display());
        }
        cells.resize(6, None);
        rows.push(cells);
    }
    Ok(rows)
}

/// rows_for_species: one row per gene of the ctg.bed (genes in sorted order): hits, best score,
/// total aligned length and contigs.
fn gm_rows(species: &str, organelle: &str, bed: &Path) -> Result<Vec<Vec<V>>> {
    let rows = read_bed(bed)?;
    if rows.is_empty() {
        return Ok(Vec::new());
    }
    let col = |i: usize| rows.iter().map(|r| r[i].as_deref()).collect::<Vec<_>>();
    let what = |c: &str| format!("{}: {c}", bed.display());
    let (from, to, score) =
        (Num::from_cells(&col(1), &what("align_from"))?, Num::from_cells(&col(2), &what("align_to"))?, Num::from_cells(&col(4), &what("score"))?);
    let genes = col(3);
    if genes.iter().any(Option::is_some) && Kind::infer(genes.iter().copied()) != Kind::Object {
        bail!("{}: gene names that pandas reads as numbers", bed.display());
    }
    let int_length = matches!((&from, &to), (Num::Int(_), Num::Int(_)));
    let mut by_gene: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (i, g) in genes.iter().enumerate() {
        if let Some(g) = g {
            by_gene.entry(g).or_default().push(i);
        }
    }
    let mut out = Vec::new();
    for (gene, idx) in by_gene {
        let max_score = match &score {
            Num::Int(v) => V::Int(idx.iter().map(|&i| v[i]).max().expect("a hit")),
            Num::Float(v) => V::Float(idx.iter().map(|&i| v[i]).filter(|x| !x.is_nan()).reduce(f64::max).unwrap_or(f64::NAN)),
        };
        let total = if int_length {
            let (Num::Int(f), Num::Int(t)) = (&from, &to) else { unreachable!() };
            V::Int(idx.iter().map(|&i| (t[i] - f[i]).abs()).sum())
        } else {
            V::Float(kahan_sum(idx.iter().map(|&i| (to.get(i) - from.get(i)).abs())))
        };
        let contigs: HashSet<&str> = idx.iter().filter_map(|&i| rows[i][0].as_deref()).collect();
        out.push(vec![
            V::str(species),
            V::str(organelle),
            V::str(gene),
            V::Int(idx.len() as i64),
            max_score,
            total,
            V::Int(contigs.len() as i64),
        ]);
    }
    Ok(out)
}

/// A float column's groupby sum as pandas computes it: NaN skipped, Kahan-compensated.
fn kahan_sum(xs: impl Iterator<Item = f64>) -> f64 {
    let (mut sum, mut comp) = (0.0f64, 0.0f64);
    for x in xs.filter(|x| !x.is_nan()) {
        let y = x - comp;
        let t = sum + y;
        comp = t - sum - y;
        sum = t;
    }
    sum
}

/// 03_gene_matrix.py: results/gene_matrix_{mito,pltd}.tsv; a species whose ctg.bed has gone is
/// purged.
pub fn gene_matrix(s: &Scope) -> Result<()> {
    for &o in &s.organelles {
        let out = s.results().join(format!("gene_matrix_{o}.tsv"));
        let (mut existing, keys) = table::load_existing(&out, &KEY)?;
        let (mut todo, mut stale) = (Vec::new(), HashSet::new());
        let (mut skipped, mut no_bed) = (0, 0);
        for (name, f) in species::discover_dirs(&s.root, o, s.species.as_ref())? {
            let k = key(&name, o);
            let Some(bed) = f.and_then(|f| f.ctg_bed) else {
                no_bed += 1;
                if keys.contains(&k) {
                    stale.insert(k);
                }
                continue;
            };
            if table::needs_recompute(&k, &keys, &out, &bed, s.force) {
                todo.push((name, bed));
            } else {
                skipped += 1;
            }
        }
        let rows: Vec<Vec<V>> =
            todo.par_iter().map(|(sp, bed)| gm_rows(sp, o, bed)).collect::<Result<Vec<_>>>()?.concat();
        if !stale.is_empty() {
            let t = &existing;
            let keep: Vec<Vec<V>> = t.rows.iter().filter(|r| !stale.contains(&t.key(r, &KEY))).cloned().collect();
            existing.rows = keep;
        }
        let merged = table::merge_rows(&existing, rows, &KEY, &GM_COLS);
        table::write_atomic(&out, &merged.to_csv(true))?;
        eprintln!(
            "[info] gene_matrix_{o}: computed={} skipped={skipped} no_bed={no_bed} purged_stale={} total_rows={} -> {}",
            todo.len(),
            stale.len(),
            merged.rows.len(),
            out.display()
        );
    }
    Ok(())
}

// ---------------------------------------------------------------- 04 core_genes

/// numpy's scalar argsort (kind="quicksort", an introsort) of doubles without NaN: the order
/// numpy 2 gives where its x86-simd-sort code doesn't run.
fn np_argsort(v: &[f64]) -> Vec<usize> {
    const SMALL_QUICKSORT: isize = 16;
    let n = v.len();
    let mut tosort: Vec<usize> = (0..n).collect();
    if n < 2 {
        return tosort;
    }
    let less = |a: f64, b: f64| a < b;
    let mut stack: Vec<(isize, isize, i32)> = Vec::new();
    let (mut pl, mut pr): (isize, isize) = (0, n as isize - 1);
    let mut cdepth: i32 = (usize::BITS - 1 - n.leading_zeros()) as i32 * 2;
    let t = &mut tosort;
    loop {
        if cdepth < 0 {
            // numpy's aheapsort on this range
            heapsort(v, &mut t[pl as usize..=pr as usize]);
        } else {
            while pr - pl > SMALL_QUICKSORT {
                let pm = pl + ((pr - pl) >> 1);
                if less(v[t[pm as usize]], v[t[pl as usize]]) {
                    t.swap(pm as usize, pl as usize);
                }
                if less(v[t[pr as usize]], v[t[pm as usize]]) {
                    t.swap(pr as usize, pm as usize);
                }
                if less(v[t[pm as usize]], v[t[pl as usize]]) {
                    t.swap(pm as usize, pl as usize);
                }
                let vp = v[t[pm as usize]];
                let mut pi = pl;
                let mut pj = pr - 1;
                t.swap(pm as usize, pj as usize);
                loop {
                    loop {
                        pi += 1;
                        if !less(v[t[pi as usize]], vp) {
                            break;
                        }
                    }
                    loop {
                        pj -= 1;
                        if !less(vp, v[t[pj as usize]]) {
                            break;
                        }
                    }
                    if pi >= pj {
                        break;
                    }
                    t.swap(pi as usize, pj as usize);
                }
                let pk = pr - 1;
                t.swap(pi as usize, pk as usize);
                cdepth -= 1;
                if pi - pl < pr - pi {
                    stack.push((pi + 1, pr, cdepth));
                    pr = pi - 1;
                } else {
                    stack.push((pl, pi - 1, cdepth));
                    pl = pi + 1;
                }
            }
            // insertion sort
            let mut pi = pl + 1;
            while pi <= pr {
                let vi = t[pi as usize];
                let vp = v[vi];
                let mut pj = pi;
                while pj > pl && less(vp, v[t[pj as usize - 1]]) {
                    t[pj as usize] = t[pj as usize - 1];
                    pj -= 1;
                }
                t[pj as usize] = vi;
                pi += 1;
            }
        }
        let Some((l, r, d)) = stack.pop() else { break };
        (pl, pr, cdepth) = (l, r, d);
    }
    tosort
}

/// numpy's aheapsort_ (1-based sift-down heapsort of the indices in `a`).
fn heapsort(v: &[f64], a: &mut [usize]) {
    let n = a.len();
    let at = |a: &[usize], i: usize| v[a[i - 1]];
    let mut l = n >> 1;
    while l > 0 {
        let tmp = a[l - 1];
        let (mut i, mut j) = (l, l << 1);
        while j <= n {
            if j < n && at(a, j) < at(a, j + 1) {
                j += 1;
            }
            if v[tmp] < at(a, j) {
                a[i - 1] = a[j - 1];
                i = j;
                j += j;
            } else {
                break;
            }
        }
        a[i - 1] = tmp;
        l -= 1;
    }
    let mut m = n;
    while m > 1 {
        let tmp = a[m - 1];
        a[m - 1] = a[0];
        m -= 1;
        let (mut i, mut j) = (1, 2);
        while j <= m {
            if j < m && at(a, j) < at(a, j + 1) {
                j += 1;
            }
            if v[tmp] < at(a, j) {
                a[i - 1] = a[j - 1];
                i = j;
                j += j;
            } else {
                break;
            }
        }
        a[i - 1] = tmp;
    }
}

/// `sort_values(col, ascending=False)` (pandas' nargsort): the array reversed, argsorted
/// ascending, and the order reversed back.
fn sort_desc(v: &[f64]) -> Vec<usize> {
    let n = v.len();
    let rev: Vec<f64> = v.iter().rev().copied().collect();
    let mut idx: Vec<usize> = np_argsort(&rev).into_iter().map(|i| n - 1 - i).collect();
    idx.reverse();
    idx
}

/// The text cells of a table column (None where pandas reads NaN, or there is no such column).
fn text_col<'a>(f: &'a Frame, col: &str) -> Vec<Option<&'a str>> {
    let i = f.idx(col);
    f.rows.iter().map(|r| i.and_then(|i| r[i].as_deref())).collect()
}

/// A column of numbers read as read_csv types it (None for a cell that is missing or not a
/// number).
fn num_col(f: &Frame, col: &str) -> Vec<Option<f64>> {
    text_col(f, col).into_iter().map(|c| c.and_then(crate::pyfmt::pandas_float)).collect()
}

/// compute_core_genes: per gene, the share of eligible species with it at all and as a single
/// copy, by prevalence (most first).
fn compute_core_genes(gm: &Frame, eligible: &HashSet<String>) -> String {
    let mut s = CORE_COLS.join("\t");
    s.push('\n');
    let n_eligible = eligible.len();
    let (species, genes) = (text_col(gm, "species"), text_col(gm, "gene"));
    let (hits, contigs) = (num_col(gm, "n_hits"), num_col(gm, "n_contigs"));
    let rows: Vec<usize> = (0..gm.len()).filter(|&r| species[r].is_some_and(|sp| eligible.contains(sp))).collect();
    if rows.is_empty() || n_eligible == 0 {
        return s;
    }
    let mut by_gene: BTreeMap<&str, (HashSet<&str>, i64)> = BTreeMap::new();
    for &r in &rows {
        let Some(g) = genes[r] else { continue };
        let e = by_gene.entry(g).or_default();
        if let Some(sp) = species[r] {
            e.0.insert(sp);
        }
        if hits[r] == Some(1.0) && contigs[r] == Some(1.0) {
            e.1 += 1;
        }
    }
    let grouped: Vec<(&str, usize, i64)> = by_gene.into_iter().map(|(g, (sp, single))| (g, sp.len(), single)).collect();
    let pct: Vec<f64> = grouped.iter().map(|g| g.1 as f64 / n_eligible as f64).collect();
    for i in sort_desc(&pct) {
        let (gene, present, single) = grouped[i];
        s += &format!(
            "{}\t{}\t{}\t{present}\t{single}\t{n_eligible}\n",
            tsv::csv_field(gene),
            crate::pyfmt::repr(pct[i]),
            crate::pyfmt::repr(single as f64 / n_eligible as f64)
        );
    }
    s
}

/// 04_core_gene_list.py: results/core_genes_{mito,pltd}.tsv from gfa_stats.tsv and the gene
/// matrices.
pub fn core_genes(s: &Scope) -> Result<()> {
    let results = s.results();
    let gs_path = results.join("gfa_stats.tsv");
    if !gs_path.exists() {
        bail!("missing {} - run gfa-stats first", gs_path.display());
    }
    let gs = Table::read_str(&gs_path)?;
    let (sp, org, status) = (gs.idx("species"), gs.idx("organelle"), gs.idx("parse_status"));
    let cell = |r: &[V], i: Option<usize>| i.and_then(|i| r[i].as_str()).map(str::to_string);
    for &o in &s.organelles {
        let gm_path = results.join(format!("gene_matrix_{o}.tsv"));
        if !gm_path.exists() {
            eprintln!("[err] missing {} - run gene-matrix first", gm_path.display());
            continue;
        }
        let gm = Frame::read_tsv(&gm_path)?;
        let eligible: HashSet<String> = gs
            .rows
            .iter()
            .filter(|r| cell(r, org).as_deref() == Some(o) && cell(r, status).as_deref() == Some("ok"))
            .filter_map(|r| cell(r, sp))
            .collect();
        let out = results.join(format!("core_genes_{o}.tsv"));
        let text = compute_core_genes(&gm, &eligible);
        fs::write(&out, &text).with_context(|| format!("writing {}", out.display()))?;
        let n_core = text.lines().skip(1).filter(|l| l.split('\t').nth(1).and_then(|x| x.parse::<f64>().ok()).is_some_and(|x| x >= 0.90)).count();
        eprintln!("[info] core_genes_{o}: n_eligible_species={} qc_core_genes(>=90% present)={n_core} -> {}", eligible.len(), out.display());
    }
    Ok(())
}

// ---------------------------------------------------------------- 05 qc_summary

/// `pd.to_numeric(col, errors="coerce")` of a column of text: the numbers (None where missing or
/// not a number), and whether pandas makes it int64 (every cell an integer) rather than float64.
fn to_numeric(cells: &[Option<&str>]) -> (Vec<Option<f64>>, bool) {
    let mut all_int = !cells.is_empty();
    let vals = cells
        .iter()
        .map(|c| {
            let t = c.map(str::trim);
            match t.and_then(|t| t.parse::<i64>().ok()) {
                Some(i) => Some(i as f64),
                None => {
                    all_int = false;
                    t.and_then(crate::pyfmt::pandas_float).filter(|x| !x.is_nan())
                }
            }
        })
        .collect();
    (vals, all_int)
}

/// A value of a numeric column as the Python holds it: an int from an int64 column, else a float
/// (NaN for missing).
fn num_v(x: Option<f64>, int: bool) -> V {
    match x {
        Some(x) if int => V::Int(x as i64),
        Some(x) => V::Float(x),
        None => nan(),
    }
}

/// One species' row of an organelle's QC frame.
struct QcRow {
    species: String,
    has_gfa: bool,
    n_subgraphs: V,
    n_fragments: V,
    dead_end_nodes: V,
    total_length: V,
    contig_source: Option<String>,
    any_circular: V,
    n_contigs: V,
    pct_unjoined: V,
    resolved_length: Option<f64>,
    has_ctg_fasta: bool,
    core_gene_pct: Option<f64>,
    size_mad_z: f64,
    cross: Option<f64>,
}

/// The rows of a dtype=str table whose `col` is `value`, grouped by species (sorted).
fn by_species<'a>(t: &'a Table, organelle: &str) -> Result<BTreeMap<&'a str, Vec<&'a [V]>>> {
    let (sp, org) = (t.idx("species").context("no species column")?, t.idx("organelle").context("no organelle column")?);
    let mut out: BTreeMap<&str, Vec<&[V]>> = BTreeMap::new();
    for r in &t.rows {
        if r[org].as_str() == Some(organelle) {
            if let Some(s) = r[sp].as_str() {
                out.entry(s).or_default().push(r);
            }
        }
    }
    Ok(out)
}

/// aggregate_gfa_stats: per species, has_gfa, n_subgraphs, the fragment subgraphs (all but closed
/// circles within CHROMOSOME_DEPTH_BAND of the length-weighted median depth), the worst dead-end
/// count and the total length.
fn aggregate_gfa(gs: &Table, organelle: &str) -> Result<Vec<QcRow>> {
    let groups = by_species(gs, organelle)?;
    let col = |name: &str| gs.idx(name).with_context(|| format!("gfa_stats.tsv: no {name} column"));
    let (c_status, c_circ) = (col("parse_status")?, col("circular")?);
    let numeric = |name: &str| -> Result<(usize, bool)> {
        let c = col(name)?;
        let cells: Vec<Option<&str>> = groups.values().flatten().map(|r| r[c].as_str()).collect();
        Ok((c, to_numeric(&cells).1))
    };
    // to_numeric runs on the organelle's whole column: int64 only if every cell is an integer
    let (c_nsub, i_nsub) = numeric("n_subgraphs")?;
    let (c_dead, i_dead) = numeric("dead_end_nodes")?;
    let (c_len, i_len) = numeric("total_length")?;
    let (c_cov, _) = numeric("avg_coverage")?;
    let num = |r: &[V], c: usize| to_numeric(&[r[c].as_str()]).0[0];
    let mut out = Vec::new();
    for (species, rows) in groups {
        let status = rows[0][c_status].as_str();
        let mut row = QcRow {
            species: species.to_string(),
            has_gfa: status != Some("missing_gfa"),
            n_subgraphs: num_v(num(rows[0], c_nsub), i_nsub),
            n_fragments: nan(),
            dead_end_nodes: nan(),
            total_length: nan(),
            contig_source: None,
            any_circular: nan(),
            n_contigs: nan(),
            pct_unjoined: nan(),
            resolved_length: None,
            has_ctg_fasta: false,
            core_gene_pct: None,
            size_mad_z: f64::NAN,
            cross: None,
        };
        if status == Some("ok") {
            let lens: Vec<Option<f64>> = rows.iter().map(|r| num(r, c_len)).collect();
            let total: f64 = lens.iter().flatten().sum();
            row.total_length = if i_len { V::Int(total as i64) } else { V::Float(total) };
            let dead = rows.iter().filter_map(|r| num(r, c_dead)).reduce(f64::max);
            row.dead_end_nodes = match dead {
                Some(d) if i_dead => V::Int(d as i64),
                Some(d) => V::Float(d),
                None => nan(),
            };
            let covs: Vec<Option<f64>> = rows.iter().map(|r| num(r, c_cov)).collect();
            let mut g: Vec<(f64, f64)> = covs.iter().zip(&lens).filter_map(|(c, l)| Some(((*c)?, (*l)?))).collect();
            if !g.is_empty() {
                g.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut cum = Vec::with_capacity(g.len());
                let mut acc = 0.0;
                for (_, l) in &g {
                    acc += l;
                    cum.push(acc);
                }
                let half = cum[cum.len() - 1] / 2.0;
                let reference = g[cum.iter().position(|&c| c >= half).expect("the last reaches half")].0;
                let (lo, hi) = (reference / CHROMOSOME_DEPTH_BAND, reference * CHROMOSOME_DEPTH_BAND);
                let chromosomes = rows
                    .iter()
                    .zip(&covs)
                    .filter(|(r, c)| {
                        r[c_circ].as_str().is_some_and(|x| x.to_lowercase() == "true") && c.is_some_and(|c| c >= lo && c <= hi)
                    })
                    .count();
                row.n_fragments = V::Int((rows.len() - chromosomes) as i64);
            }
        }
        out.push(row);
    }
    Ok(out)
}

/// aggregate_contig_stats, into the rows: the contig source, and for resolved contigs (from a
/// ctg.fasta) any circular, how many, the share that are unjoined graph segments and their total
/// length.
fn aggregate_contigs(cs: &Table, organelle: &str, rows: &mut [QcRow]) -> Result<()> {
    let groups = by_species(cs, organelle)?;
    let col = |name: &str| cs.idx(name).with_context(|| format!("contig_stats.tsv: no {name} column"));
    let (c_src, c_circ, c_nv, c_len) = (col("contig_source")?, col("circular")?, col("nv")?, col("length")?);
    for row in rows.iter_mut() {
        let Some(group) = groups.get(row.species.as_str()) else { continue };
        let src = |r: &&[V], s: &str| r[c_src].as_str() == Some(s);
        row.contig_source = Some(
            if group.iter().any(|r| src(r, "ctg_fasta")) {
                "ctg_fasta"
            } else if group.iter().any(|r| src(r, "gfa_fallback")) {
                "gfa_fallback"
            } else {
                "no_assembly"
            }
            .to_string(),
        );
        let resolved: Vec<&&[V]> = group.iter().filter(|r| src(r, "ctg_fasta")).collect();
        if resolved.is_empty() {
            continue;
        }
        let circular = |r: &&&[V]| r[c_circ].as_str() == Some("true");
        row.any_circular = V::Bool(resolved.iter().any(circular));
        row.n_contigs = V::Int(resolved.len() as i64);
        let unjoined = resolved
            .iter()
            .filter(|r| to_numeric(&[r[c_nv].as_str()]).0[0] == Some(1.0) && !circular(r))
            .count();
        row.pct_unjoined = V::Float(unjoined as f64 / resolved.len() as f64);
        let lens: Vec<Option<&str>> = resolved.iter().map(|r| r[c_len].as_str()).collect();
        row.resolved_length = Some(to_numeric(&lens).0.iter().flatten().sum());
    }
    Ok(())
}

/// core_gene_completeness: per species, the share of the QC core genes (present in 90% or more
/// of species) it has.
fn core_gene_completeness(gm: &Frame, core: &Frame) -> HashMap<String, f64> {
    let pct = num_col(core, "pct_present");
    let qc_core: HashSet<&str> = text_col(core, "gene")
        .into_iter()
        .zip(&pct)
        .filter(|(_, p)| p.is_some_and(|p| p >= QC_CORE_GENE_PRESENCE_THRESHOLD))
        .filter_map(|(g, _)| g)
        .collect();
    let mut present: HashMap<&str, HashSet<&str>> = HashMap::new();
    if qc_core.is_empty() {
        return HashMap::new();
    }
    let hits = num_col(gm, "n_hits");
    for ((sp, g), h) in text_col(gm, "species").into_iter().zip(text_col(gm, "gene")).zip(&hits) {
        if let (Some(sp), Some(g)) = (sp, g) {
            if qc_core.contains(g) && h.is_some_and(|h| h >= 1.0) {
                present.entry(sp).or_default().insert(g);
            }
        }
    }
    present.into_iter().map(|(sp, genes)| (sp.to_string(), genes.len() as f64 / qc_core.len() as f64)).collect()
}

/// numpy's median of values without NaN (None for none).
fn median(v: &mut [f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    Some(if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 })
}

/// size_mad_z: the MAD z-score of each assembly's size (its resolved contigs' total length if it
/// has resolved contigs, else its graph's) against its genus (3 or more sized) or the dataset.
fn size_mad_z(rows: &mut [QcRow]) {
    let sizes: Vec<Option<f64>> = rows
        .iter()
        .map(|r| match (r.has_ctg_fasta, r.resolved_length) {
            (true, Some(l)) => Some(l),
            _ => r.total_length.num().filter(|x| !x.is_nan()),
        })
        .collect();
    let stats = |vals: &[f64]| -> (f64, f64) {
        let med = median(&mut vals.to_vec()).unwrap_or(f64::NAN);
        let mut dev: Vec<f64> = vals.iter().map(|v| (v - med).abs()).collect();
        (med, median(&mut dev).unwrap_or(f64::NAN))
    };
    let all: Vec<f64> = sizes.iter().flatten().copied().collect();
    let (global_med, global_mad) = stats(&all);
    let mut genera: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (i, r) in rows.iter().enumerate() {
        genera.entry(r.species.split('_').next().unwrap_or("")).or_default().push(i);
    }
    let mut z = vec![f64::NAN; rows.len()];
    for idx in genera.into_values() {
        let idx: Vec<usize> = idx.into_iter().filter(|&i| sizes[i].is_some()).collect();
        let (med, mut mad) = if idx.len() >= 3 {
            let vals: Vec<f64> = idx.iter().map(|&i| sizes[i].unwrap()).collect();
            stats(&vals)
        } else {
            (global_med, global_mad)
        };
        if idx.len() >= 3 && mad == 0.0 {
            mad = global_mad;
        }
        for &i in &idx {
            z[i] = if mad == 0.0 { 0.0 } else { (sizes[i].unwrap() - med) / (1.4826 * mad) };
        }
    }
    for (r, z) in rows.iter_mut().zip(z) {
        r.size_mad_z = z;
    }
}

/// fasta_total_length: the sequence characters of a FASTA (lines stripped of surrounding white
/// space).
fn fasta_total_length(path: &Path) -> Result<i64> {
    let text = fs::read(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(text.split(|&b| b == b'\n').filter(|l| !l.starts_with(b">")).map(|l| l.trim_ascii().len() as i64).sum())
}

/// minimap_utils.run_asm5 with the mito as reference: per-sequence aligned intervals of the
/// target (mito) and query (plastid); none if minimap2 can't run, runs over two minutes, or
/// writes a line that isn't PAF (the species is then left out); no intervals if it fails.
fn run_asm5(minimap2: &Path, mito: &Path, pltd: &Path) -> Option<(i64, i64)> {
    let mut child = Command::new(minimap2)
        .args(["-x", "asm5"])
        .arg(mito)
        .arg(pltd)
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .ok()?;
    let mut stdout = child.stdout.take()?;
    let reader = std::thread::spawn(move || {
        let mut s = Vec::new();
        stdout.read_to_end(&mut s).map(|_| s)
    });
    let start = Instant::now();
    let status = loop {
        match child.try_wait() {
            Ok(Some(st)) => break st,
            Ok(None) if start.elapsed() > MINIMAP2_TIMEOUT => {
                let _ = child.kill();
                let _ = child.wait();
                return None;
            }
            Ok(None) => std::thread::sleep(Duration::from_millis(20)),
            Err(_) => return None,
        }
    };
    let out = reader.join().ok()?.ok()?;
    let (mut query, mut target): (HashMap<String, Vec<(i64, i64)>>, HashMap<String, Vec<(i64, i64)>>) = Default::default();
    if status.success() {
        for line in String::from_utf8_lossy(&out).lines() {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 12 {
                continue;
            }
            let int = |i: usize| f[i].trim().parse::<i64>().ok();
            for i in [1, 2, 3, 6, 7, 8, 9, 10, 11] {
                int(i)?;
            }
            query.entry(f[0].to_string()).or_default().push((int(2)?, int(3)?));
            target.entry(f[5].to_string()).or_default().push((int(7)?, int(8)?));
        }
    }
    Some((merged_aligned_length(target), merged_aligned_length(query)))
}

/// build_status: pass, flag or fail and the reasons, by the gate's rules.
fn build_status(r: &QcRow, organelle: &str) -> (String, String) {
    let (mut fail, mut flag): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    let present = |v: &V| v.num().filter(|x| !x.is_nan());
    if !r.has_gfa {
        fail.push("missing_gfa".into());
    } else if present(&r.n_subgraphs) == Some(0.0) {
        fail.push("empty_assembly".into());
    } else {
        if let Some(den) = present(&r.dead_end_nodes) {
            if den > DEAD_END_FAIL_THRESHOLD {
                fail.push("dead_end_nodes>2".into());
            } else if den > DEAD_END_FLAG_THRESHOLD {
                flag.push("dead_end_nodes>0".into());
            }
        }
        if let Some(n) = present(&r.n_fragments).or_else(|| present(&r.n_subgraphs)) {
            if n >= FRAGMENTATION_FAIL_THRESHOLD {
                fail.push("fragmented(n_fragment_subgraphs>=10)".into());
            } else if n >= FRAGMENTATION_FLAG_THRESHOLD {
                flag.push("fragmented(n_fragment_subgraphs>=5)".into());
            }
        }
        let circular = match r.any_circular {
            V::Bool(b) => Some(b),
            _ => None,
        };
        if circular == Some(false) {
            flag.push("non_circular".into());
        }
        if r.size_mad_z.abs() > SIZE_Z_FLAG_THRESHOLD {
            flag.push("size_outlier(|z|>4)".into());
        }
        if let Some(c) = r.core_gene_pct {
            if c < CORE_GENE_FAIL_THRESHOLD {
                fail.push("core_gene_pct<0.50".into());
            } else if c < CORE_GENE_FLAG_THRESHOLD {
                flag.push("core_gene_pct<0.80".into());
            }
        }
        if !r.has_ctg_fasta {
            if r.contig_source.as_deref() == Some("ctg_fasta") {
                flag.push("no_resolved_ctg_fasta(unjoined)".into());
            } else {
                flag.push("no_resolved_ctg_fasta".into());
            }
        }
        let complete_plastid = organelle == "pltd"
            && circular == Some(true)
            && r.core_gene_pct.is_some_and(|c| c >= QC_CORE_GENE_PRESENCE_THRESHOLD);
        if let Some(cof) = r.cross.filter(|_| !complete_plastid) {
            if cof > CROSS_ORG_FAIL_THRESHOLD {
                fail.push("high_cross_organelle_alignment(>35%)".into());
            } else if cof > CROSS_ORG_FLAG_THRESHOLD {
                flag.push("elevated_cross_organelle_alignment(>15%)".into());
            }
        }
    }
    if !fail.is_empty() {
        fail.extend(flag);
        ("fail".into(), fail.join(";"))
    } else if !flag.is_empty() {
        ("flag".into(), flag.join(";"))
    } else {
        ("pass".into(), String::new())
    }
}

/// 05_qc_summary.py: results/qc_summary.tsv, one row per species and organelle.
pub fn qc_summary(s: &Scope) -> Result<()> {
    let results = s.results();
    let gs = Table::read_str(&results.join("gfa_stats.tsv"))?;
    let cs = Table::read_str(&results.join("contig_stats.tsv"))?;
    let mut frames: Vec<(&str, Vec<QcRow>)> = Vec::new();
    for &o in &s.organelles {
        let gm = Frame::read_tsv(&results.join(format!("gene_matrix_{o}.tsv")))?;
        let core = Frame::read_tsv(&results.join(format!("core_genes_{o}.tsv")))?;
        let mut rows = aggregate_gfa(&gs, o)?;
        aggregate_contigs(&cs, o, &mut rows)?;
        let cgp = core_gene_completeness(&gm, &core);
        for r in rows.iter_mut() {
            let n = r.n_contigs.num().filter(|x| !x.is_nan());
            let p = r.pct_unjoined.num().filter(|x| !x.is_nan());
            let unjoined = n.is_some_and(|n| n >= UNJOINED_MIN_CONTIGS) && p.is_some_and(|p| p >= UNJOINED_PCT_THRESHOLD);
            r.has_ctg_fasta = r.contig_source.as_deref() == Some("ctg_fasta") && !unjoined;
            r.core_gene_pct = cgp.get(&r.species).copied();
        }
        size_mad_z(&mut rows);
        frames.push((o, rows));
    }
    if s.organelles.len() == 2 {
        cross_organelle(s, &mut frames)?;
    }
    let mut cols: Vec<Vec<(Dtype, Vec<V>)>> = (0..QC_COLS.len()).map(|_| Vec::new()).collect();
    let mut counts: BTreeMap<(String, String), usize> = BTreeMap::new();
    for (o, rows) in &frames {
        let mut vals: Vec<Vec<V>> = (0..QC_COLS.len()).map(|_| Vec::with_capacity(rows.len())).collect();
        for r in rows {
            let (status, reasons) = build_status(r, o);
            *counts.entry((o.to_string(), status.clone())).or_default() += 1;
            let row = [
                V::str(&r.species),
                V::str(*o),
                V::Bool(r.has_gfa),
                V::Bool(r.has_ctg_fasta),
                r.n_subgraphs.clone(),
                r.any_circular.clone(),
                r.dead_end_nodes.clone(),
                r.total_length.clone(),
                V::Float(r.size_mad_z),
                V::Float(r.core_gene_pct.unwrap_or(f64::NAN)),
                r.n_contigs.clone(),
                r.pct_unjoined.clone(),
                V::Float(r.cross.unwrap_or(f64::NAN)),
                V::Str(status),
                V::Str(reasons),
                r.n_fragments.clone(),
            ];
            for (c, v) in row.into_iter().enumerate() {
                vals[c].push(v);
            }
        }
        for (c, v) in vals.into_iter().enumerate() {
            cols[c].push(table::column(v));
        }
    }
    let cols: Vec<(Dtype, Vec<V>)> = cols.into_iter().map(table::concat_columns).collect();
    let n = cols.first().map_or(0, |c| c.1.len());
    let mut text = QC_COLS.join("\t");
    text.push('\n');
    for i in 0..n {
        text += &cols.iter().map(|(d, v)| table::cell_text(&v[i], *d)).collect::<Vec<_>>().join("\t");
        text.push('\n');
    }
    let out = results.join("qc_summary.tsv");
    fs::write(&out, text).with_context(|| format!("writing {}", out.display()))?;
    let counts: Vec<String> = counts.iter().map(|((o, st), n)| format!("{o} {st} {n}")).collect();
    eprintln!("[info] qc_summary: {n} rows -> {} ({})", out.display(), counts.join(", "));
    Ok(())
}

/// The cross-organelle share of each species with resolved contigs of both organelles.
fn cross_organelle(s: &Scope, frames: &mut [(&str, Vec<QcRow>)]) -> Result<()> {
    let ctg = |rows: &[QcRow]| -> HashMap<String, bool> { rows.iter().map(|r| (r.species.clone(), r.has_ctg_fasta)).collect() };
    let (mito, pltd) = (ctg(&frames[0].1), ctg(&frames[1].1));
    let mut eligible: Vec<&String> = mito.keys().filter(|sp| mito[*sp] && pltd.get(*sp) == Some(&true)).collect();
    eligible.sort();
    // on PATH, else where the Python's minimap_utils looks
    let default = PathBuf::from(super::resolve::MINIMAP2_DEFAULT);
    let Some(minimap2) = which("minimap2").or_else(|| default.is_file().then_some(default)) else {
        eprintln!("[warn] minimap2 is not on PATH: no cross-organelle check");
        return Ok(());
    };
    let fracs: Vec<(String, Option<f64>, Option<f64>)> = eligible
        .par_iter()
        .map(|sp| -> Result<Option<(String, Option<f64>, Option<f64>)>> {
            let m = species::resolve_species(&s.root.join("data/mito").join(sp), "mito")?;
            let p = species::resolve_species(&s.root.join("data/plastid").join(sp), "pltd")?;
            let (Some(m), Some(p)) = (m, p) else { return Ok(None) };
            let Some((m_al, p_al)) = run_asm5(&minimap2, &m.ctg_fasta, &p.ctg_fasta) else { return Ok(None) };
            let (m_len, p_len) = (fasta_total_length(&m.ctg_fasta)?, fasta_total_length(&p.ctg_fasta)?);
            let frac = |a: i64, n: i64| (n != 0).then(|| a as f64 / n as f64);
            Ok(Some((sp.to_string(), frac(m_al, m_len), frac(p_al, p_len))))
        })
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect();
    let (m, p): (HashMap<&str, f64>, HashMap<&str, f64>) = (
        fracs.iter().filter_map(|(sp, m, _)| Some((sp.as_str(), (*m)?))).collect(),
        fracs.iter().filter_map(|(sp, _, p)| Some((sp.as_str(), (*p)?))).collect(),
    );
    for r in frames[0].1.iter_mut() {
        r.cross = m.get(r.species.as_str()).copied();
    }
    for r in frames[1].1.iter_mut() {
        r.cross = p.get(r.species.as_str()).copied();
    }
    Ok(())
}

/// qc_reference.poa_name: a dataset gene name as poa run names it.
fn poa_name(gene: &str) -> String {
    if gene == "rrn4" {
        "rrn4.5".into()
    } else if gene.starts_with("trn") {
        gene.replace('_', "-")
    } else {
        gene.into()
    }
}

/// qc_reference.build_qc_reference: the reference `poa run`'s sample QC scores against, from the
/// dataset's tables: core_genes.tsv (genes in at least 90% of eligible species, by organelle) and
/// size_reference.tsv (median and MAD of assembly size, by organelle and genus, `*` for all).
pub fn qc_reference(s: &Scope, out: &Path) -> Result<()> {
    let res = s.results();
    fs::create_dir_all(out).with_context(|| format!("creating {}", out.display()))?;
    let num = |f: &Frame, r: usize, c: &str| f.get(r, c).and_then(crate::pyfmt::pandas_float);
    let mut core: Vec<(&str, String)> = Vec::new();
    for org in ["mito", "pltd"] {
        let cg = Frame::read_tsv(&res.join(format!("core_genes_{org}.tsv")))?;
        let mut genes: Vec<&str> = (0..cg.len())
            .filter(|&r| num(&cg, r, "pct_present").is_some_and(|p| p >= QC_CORE_GENE_PRESENCE_THRESHOLD))
            .filter_map(|r| cg.get(r, "gene"))
            .collect();
        genes.sort();
        core.extend(genes.into_iter().map(|g| (org, poa_name(g))));
    }
    let text = if core.is_empty() {
        "\n".to_string()
    } else {
        let mut t = String::from("organelle\tgene\n");
        core.iter().for_each(|(o, g)| t += &format!("{o}\t{g}\n"));
        t
    };
    fs::write(out.join("core_genes.tsv"), text)?;

    let qc = Frame::read_tsv(&res.join("qc_summary.tsv"))?;
    let cs = Frame::read_tsv(&res.join("contig_stats.tsv"))?;
    // resolved contigs' total length per assembly (a group of only missing lengths sums to 0)
    let mut resolved: HashMap<(&str, &str), f64> = HashMap::new();
    for r in 0..cs.len() {
        if cs.get(r, "contig_source") != Some("ctg_fasta") {
            continue;
        }
        let (Some(sp), Some(o)) = (cs.get(r, "species"), cs.get(r, "organelle")) else { continue };
        *resolved.entry((sp, o)).or_insert(0.0) += num(&cs, r, "length").unwrap_or(0.0);
    }
    let mut all: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
    let mut by_genus: BTreeMap<&str, BTreeMap<&str, Vec<f64>>> = BTreeMap::new();
    for r in 0..qc.len() {
        let Some(o) = qc.get(r, "organelle") else { continue };
        let sp = qc.get(r, "species");
        let has_ctg = qc.get(r, "has_ctg_fasta").is_some_and(|v| v.to_lowercase() == "true");
        let res_len = sp.and_then(|sp| resolved.get(&(sp, o)).copied());
        let size = match res_len {
            Some(l) if has_ctg => Some(l),
            _ => num(&qc, r, "total_length"),
        };
        let Some(size) = size else { continue };
        all.entry(o).or_default().push(size);
        if let Some(sp) = sp {
            let genus = sp.split('_').next().unwrap_or(sp);
            by_genus.entry(o).or_default().entry(genus).or_default().push(size);
        }
    }
    let stats = |v: &[f64]| {
        let med = median(&mut v.to_vec()).expect("a group has sizes");
        let mut dev: Vec<f64> = v.iter().map(|x| (x - med).abs()).collect();
        (v.len(), med, median(&mut dev).expect("a group has sizes"))
    };
    let mut rows = Vec::new();
    for (o, sizes) in &all {
        rows.push((*o, "*", stats(sizes)));
        for (genus, gs) in by_genus.get(o).into_iter().flatten() {
            rows.push((*o, *genus, stats(gs)));
        }
    }
    let text = if rows.is_empty() {
        "\n".to_string()
    } else {
        let mut t = String::from("organelle\tgenus\tn\tmedian\tmad\n");
        rows.iter().for_each(|(o, g, (n, med, mad))| t += &format!("{o}\t{g}\t{n}\t{med:.1}\t{mad:.1}\n"));
        t
    };
    fs::write(out.join("size_reference.tsv"), text)?;
    let n_core: BTreeMap<&str, usize> = core.iter().fold(BTreeMap::new(), |mut m, (o, _)| {
        *m.entry(*o).or_default() += 1;
        m
    });
    let n_core: Vec<String> = n_core.iter().map(|(o, n)| format!("'{o}': {n}")).collect();
    eprintln!("[info] qc_reference: core genes {{{}}}, {} size rows -> {}", n_core.join(", "), rows.len(), out.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn argsort_matches_a_stable_sort_where_there_are_no_ties() {
        let v: Vec<f64> = (0..200).map(|i| ((i * 7919) % 211) as f64).collect();
        let idx = np_argsort(&v);
        let mut want: Vec<usize> = (0..v.len()).collect();
        want.sort_by(|&a, &b| v[a].total_cmp(&v[b]));
        assert_eq!(idx, want);
    }

    #[test]
    fn gc_as_seqkit() {
        assert_eq!(seqkit_gc(b"GGCCSSNNATacgt"), 60.0);
        assert!(seqkit_gc(b"NNNN").is_nan());
        // ties round to even, as Go's %.2f: 97/800 = 12.125
        let s: Vec<u8> = std::iter::repeat_n(b'G', 97).chain(std::iter::repeat_n(b'A', 703)).collect();
        assert_eq!(seqkit_gc(&s), 12.12);
    }
}
