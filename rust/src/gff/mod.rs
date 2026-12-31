//! The GFF export: gff_export/build_gff.py of the Python poa (its module docstring is the
//! specification; the comments here give the why of each step). One standardised, hierarchical
//! GFF3 per assembly from every raw gene call, editing's corrected calls and trans_splicing's
//! reconstructions: overlapping hits of a gene collapse to loci, protein-coding and tRNA loci
//! chain into cis-spliced genes, every locus or chain is a copy (`gene-X`, `gene-X-2`, ...), and
//! the corrections claim the loci they were computed on. Each contig gets its region row and,
//! with a unitig map, every feature its unitig coordinates, plus a unitig-level GFF (unitig.rs).
//!
//! Where the output depends on pandas or Python (sort stability, sums, number formats), this
//! does as they do; each place says so.

mod foreign;
pub(crate) mod unitig;

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};

use crate::frame::Frame;
use crate::{data, pyfmt, species, splicing};

const ORGANELLES: [&str; 2] = ["mito", "pltd"];
/// A cis-spliced gene's reconstruction must agree with the HMM evidence: every exon overlaps a
/// raw hit for the gene and extends no further than this past it.
const CIS_MAX_EXTENSION: i64 = 100;
/// A shorter gap between consecutive model pieces is one exon whose HMM hit broke.
const MIN_INTRON: i64 = 250;
/// Successive exons' HMM ranges may overlap a little at envelope edges.
const MODEL_OVERLAP_TOL: i64 = 60;
/// Below this share of its gene's usual model span a copy is tagged partial.
const PARTIAL_COVERAGE: f64 = 0.8;
/// Extra tRNA copies need tRNAscan-SE at least this AND an oatkDB hit.
const TRNASCAN_SUPPORT: f64 = 35.0;

fn max_intron(organelle: &str) -> i64 {
    if organelle == "mito" { 8000 } else { 4000 }
}

/// gff_attrs: `k=v;...` of the attributes with a value (None and empty ones left out).
fn attrs(pairs: &[(&str, Option<String>)]) -> String {
    pairs
        .iter()
        .filter_map(|(k, v)| v.as_deref().filter(|v| !v.is_empty()).map(|v| format!("{k}={v}")))
        .collect::<Vec<_>>()
        .join(";")
}

/// Python's `f"{x:.{n}f}"` (Rust's `{:.n}` rounds the same way; nan and inf as Python writes them).
fn fixed(x: f64, n: usize) -> String {
    if x.is_nan() {
        "nan".into()
    } else if x.is_infinite() {
        if x > 0.0 { "inf" } else { "-inf" }.into()
    } else {
        format!("{x:.n$}")
    }
}

/// Python's `f"{x:.{n}e}"`: an exponent of at least two digits, with its sign.
fn sci(x: f64, n: usize) -> String {
    if !x.is_finite() {
        return fixed(x, n);
    }
    let s = format!("{x:.n$e}");
    let (m, e) = s.split_once('e').expect("{:e} has an exponent");
    let e: i32 = e.parse().expect("{:e} exponent");
    format!("{m}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
}

/// A number cell as pandas reads it (missing, or not a number: None).
fn num(t: &Frame, r: usize, col: &str) -> Option<f64> {
    t.get(r, col).and_then(|s| s.trim().parse::<f64>().ok())
}

/// An integer cell, `int()` of what pandas reads (an integer, or a float in a column with
/// missing values).
fn int(t: &Frame, r: usize, col: &str) -> Option<i64> {
    let s = t.get(r, col)?.trim();
    s.parse::<i64>().ok().or_else(|| s.parse::<f64>().ok().filter(|x| x.is_finite()).map(|x| x.trunc() as i64))
}

fn text<'a>(t: &'a Frame, r: usize, col: &str) -> &'a str {
    t.get(r, col).unwrap_or("")
}

/// `str(x).lower() == "true"` of a cell (a bool column, or text).
fn is_true(t: &Frame, r: usize, col: &str) -> bool {
    t.get(r, col).is_some_and(|s| s.eq_ignore_ascii_case("true"))
}

/// One raw gene call (a row of gene_calls.tsv).
#[derive(Clone, Debug)]
struct Hit {
    contig: String,
    start: i64,
    end: i64,
    gene: String,
    score: f64,
    strand: String,
    source: String,
    hmm_from: Option<f64>,
    hmm_to: Option<f64>,
}

/// hit_strength: bitscores as they are, barrnap E-values as -log10 (0.0 means below double
/// precision); used only to pick a strand and a representative within one overlapping cluster.
fn strength(h: &Hit) -> f64 {
    if h.source == "barrnap" {
        if h.score <= 0.0 { 300.0 } else { -h.score.log10() }
    } else {
        h.score
    }
}

/// Python's `max(xs, key=hit_strength)`: the first of the strongest.
fn strongest<'a>(xs: impl IntoIterator<Item = &'a Hit>) -> &'a Hit {
    let mut it = xs.into_iter();
    let mut best = it.next().expect("a cluster has a hit");
    for h in it {
        if strength(h) > strength(best) {
            best = h;
        }
    }
    best
}

/// The hits' indices sorted by start (`sort_values("start")`), grouped by contig in order of first
/// appearance (`groupby(sort=False)`), and cut into runs of overlapping hits (a hit joins the run
/// while it starts before the run's furthest end). pandas sorts with numpy's quicksort, which
/// need not keep the order of equal starts; a stable sort here. A run's members and its loci do
/// not depend on that order, only which of two equally strong hits is taken first.
fn overlap_clusters(hits: &[Hit]) -> Vec<Vec<usize>> {
    let mut order: Vec<usize> = (0..hits.len()).collect();
    order.sort_by_key(|&i| hits[i].start);
    let mut contigs: Vec<&str> = Vec::new();
    let mut by: HashMap<&str, Vec<usize>> = HashMap::new();
    for i in order {
        let c = hits[i].contig.as_str();
        by.entry(c).or_insert_with(|| {
            contigs.push(c);
            Vec::new()
        });
        by.get_mut(c).unwrap().push(i);
    }
    let mut out = Vec::new();
    for c in contigs {
        let (mut cluster, mut end): (Vec<usize>, i64) = (Vec::new(), -1);
        for &i in &by[c] {
            if cluster.is_empty() || hits[i].start < end {
                cluster.push(i);
                end = end.max(hits[i].end);
            } else {
                out.push(std::mem::replace(&mut cluster, vec![i]));
                end = hits[i].end;
            }
        }
        if !cluster.is_empty() {
            out.push(cluster);
        }
    }
    out
}

/// One genomic locus of a gene: overlapping hits collapsed (antisense members dropped in favour
/// of the strongest hit's strand).
#[derive(Clone, Debug)]
struct Locus {
    contig: String,
    start: i64,
    end: i64,
    strand: String,
    score: f64,
    hmm_from: Option<i64>,
    hmm_to: Option<i64>,
    hits: Vec<Hit>,
}

/// collapse_hits: one gene's hits as loci.
fn collapse_hits(hits: &[Hit]) -> Vec<Locus> {
    overlap_clusters(hits)
        .into_iter()
        .map(|cluster| {
            let best = strongest(cluster.iter().map(|&i| &hits[i]));
            let keep: Vec<&Hit> = cluster.iter().map(|&i| &hits[i]).filter(|c| c.strand == best.strand).collect();
            let model: Vec<&Hit> = keep.iter().copied().filter(|c| c.source == "oatkDB" && c.hmm_from.is_some()).collect();
            let first_max = |xs: &mut dyn Iterator<Item = f64>| xs.fold(None, |m: Option<f64>, x| Some(m.map_or(x, |m| if x > m { x } else { m })));
            Locus {
                contig: best.contig.clone(),
                start: keep.iter().map(|c| c.start).min().unwrap(),
                end: keep.iter().map(|c| c.end).max().unwrap(),
                strand: best.strand.clone(),
                score: if model.is_empty() { strength(best) } else { first_max(&mut model.iter().map(|c| c.score)).unwrap() },
                hmm_from: model.iter().filter_map(|c| c.hmm_from).reduce(f64::min).map(|x| x.trunc() as i64),
                hmm_to: first_max(&mut model.iter().filter_map(|c| c.hmm_to)).map(|x| x.trunc() as i64),
                hits: keep.into_iter().cloned().collect(),
            }
        })
        .collect()
}

/// chain_exons: a gene's loci grouped into cis-spliced genes: same contig and strand, intron up to
/// max_intron, and each exon picking up the gene model where the previous one left off. A second
/// copy restarts the model, so it never extends a chain. A gap under MIN_INTRON is no intron: the
/// two pieces merge into one exon.
fn chain_exons(loci: Vec<Locus>, organelle: &str) -> Vec<Vec<Locus>> {
    let mut loci = loci;
    // (contig, strand, start or -end): unique within a gene, as loci are disjoint
    loci.sort_by(|a, b| {
        let key = |l: &Locus| (l.contig.clone(), l.strand.clone(), if l.strand != "-" { l.start } else { -l.end });
        key(a).cmp(&key(b))
    });
    let mut chains: Vec<Vec<Locus>> = Vec::new();
    for loc in loci {
        let mut best: Option<(usize, i64)> = None;
        for (ci, chain) in chains.iter().enumerate() {
            let last = chain.last().unwrap();
            let (Some(from), Some(last_to)) = (loc.hmm_from, last.hmm_to) else { continue };
            if last.contig != loc.contig || last.strand != loc.strand {
                continue;
            }
            let gap = if loc.strand != "-" { loc.start - last.end } else { last.start - loc.end };
            if !(0 <= gap && gap <= max_intron(organelle)) {
                continue;
            }
            if from < last_to - MODEL_OVERLAP_TOL || loc.hmm_to.is_some_and(|t| t <= last_to) {
                continue;
            }
            if best.is_none_or(|(_, g)| gap < g) {
                best = Some((ci, gap));
            }
        }
        match best {
            Some((ci, gap)) if gap < MIN_INTRON => {
                let last = chains[ci].last_mut().unwrap();
                last.start = last.start.min(loc.start);
                last.end = last.end.max(loc.end);
                if loc.score > last.score {
                    last.score = loc.score;
                }
                last.hmm_to = loc.hmm_to;
                last.hits.extend(loc.hits);
            }
            Some((ci, _)) => chains[ci].push(loc),
            None => chains.push(vec![loc]),
        }
    }
    chains
}

/// merge_intervals of sorted intervals.
fn merge_intervals(ivs: &[(i64, i64)]) -> Vec<(i64, i64)> {
    let mut out: Vec<(i64, i64)> = Vec::new();
    for &(s, e) in ivs {
        match out.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

fn covered_model_bp(spans: &mut [(i64, i64)]) -> i64 {
    spans.sort();
    merge_intervals(spans).iter().map(|(s, e)| e - s + 1).sum()
}

/// expected_model_spans: (organelle, gene) -> median across species of the model span that
/// species' oatkDB hits cover (pandas' groupby median: the middle value, or the mean of the two).
fn expected_model_spans(raw: &[(String, String, Hit)]) -> HashMap<(String, String), f64> {
    let mut per: BTreeMap<(String, String, String), Vec<(i64, i64)>> = BTreeMap::new();
    for (sp, org, h) in raw {
        if let (true, Some(f)) = (h.source == "oatkDB", h.hmm_from) {
            let t = h.hmm_to.unwrap_or(f64::NAN);
            per.entry((org.clone(), h.gene.clone(), sp.clone())).or_default().push((f as i64, t as i64));
        }
    }
    let mut by_gene: BTreeMap<(String, String), Vec<f64>> = BTreeMap::new();
    for ((org, gene, _), mut spans) in per {
        by_gene.entry((org, gene)).or_default().push(covered_model_bp(&mut spans) as f64);
    }
    by_gene
        .into_iter()
        .map(|(k, mut v)| {
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let n = v.len();
            let m = if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 };
            (k, m)
        })
        .collect()
}

fn model_coverage(chain: &[Locus], expected: Option<f64>) -> Option<f64> {
    let mut spans: Vec<(i64, i64)> = chain.iter().filter_map(|l| Some((l.hmm_from?, l.hmm_to?))).collect();
    let expected = expected.filter(|&e| e != 0.0)?;
    if spans.is_empty() {
        return None;
    }
    let c = covered_model_bp(&mut spans) as f64 / expected;
    Some(if c < 1.0 { c } else { 1.0 })
}

/// resolve_trna_identity: one identity per tRNA locus (the same locus is hit by many oatkDB tRNA
/// models): tRNAscan-SE's where it called one, else the strongest oatkDB model's (oatkDB's for
/// CAU, which tRNAscan-SE calls Met). tRNAscan-SE hits stay, relabelled, as support; other
/// models' hits go. In the order pandas keeps them (`loc[list(keep)]`).
fn resolve_trna_identity(hits: &[Hit]) -> Vec<Hit> {
    let mut out = Vec::new();
    for cluster in overlap_clusters(hits) {
        let members: Vec<&Hit> = cluster.iter().map(|&i| &hits[i]).collect();
        let ts: Vec<&Hit> = members.iter().copied().filter(|c| c.source == "tRNAscan-SE").collect();
        let mut name = strongest(if ts.is_empty() { members.clone() } else { ts }).gene.clone();
        if name == "trnM-CAU" {
            let cau: Vec<&Hit> = members.iter().copied().filter(|c| c.source == "oatkDB" && c.gene.ends_with("-CAU")).collect();
            if !cau.is_empty() {
                name = strongest(cau).gene.clone();
            }
        }
        for c in members {
            if c.gene == name || c.source == "tRNAscan-SE" {
                out.push(Hit { gene: name.clone(), ..c.clone() });
            }
        }
    }
    out
}

/// trna_supported: both predictors agree, or it's a near-complete intron-split tRNA chain, which
/// tRNAscan-SE misses.
fn trna_supported(c: &Copy) -> bool {
    if c.loci.len() > 1 && !c.partial {
        return true;
    }
    let hits = || c.loci.iter().flat_map(|l| &l.hits);
    hits().any(|h| h.source == "oatkDB") && hits().any(|h| h.source == "tRNAscan-SE" && h.score >= TRNASCAN_SUPPORT)
}

/// One exon of a protein-coding gene (half-open, 0-based).
#[derive(Clone, Debug)]
struct Part {
    contig: String,
    start: i64,
    end: i64,
    strand: String,
    score: f64,
    exon_number: i64,
    phase: Option<i64>,
}

/// A predicted RNA-editing site of a corrected gene.
#[derive(Clone, Debug)]
struct Edit {
    pos: i64,
    /// the exon (trans_splicing's slot) the edit sits on
    slot: Option<i64>,
    /// `C>U`, or `U>C` with reverse editing
    edit: Option<String>,
    /// None where pandas read it as missing, which Python writes `nan`
    aa: Option<String>,
}

/// A frameshift of a corrected gene.
#[derive(Clone, Debug)]
struct Shift {
    start: i64,
    end: i64,
    n_bases: i64,
    slot: Option<i64>,
    window: (Option<i64>, Option<i64>),
    near_end: bool,
}

/// window_attr: a frameshift's uncertainty window as 1-based start-end, when it's wider than the
/// bases skipped.
fn window_attr(f: &Shift) -> Option<String> {
    let (Some(ws), Some(we)) = f.window else { return None };
    if ws == f.start && we == f.end {
        return None;
    }
    Some(format!("{}-{we}", ws + 1))
}

/// One copy of a gene: a raw locus or chain (`loci`), or a correction (`tier`, `parts`).
#[derive(Clone, Debug, Default)]
struct Copy {
    /// for the suffix of the copy a repeat copy names (Python's id())
    id: usize,
    loci: Vec<Locus>,
    score: f64,
    coverage: Option<f64>,
    partial: bool,
    tier: Option<&'static str>,
    parts: Vec<Part>,
    junctions: Vec<String>,
    edits: Vec<Edit>,
    frameshifts: Vec<Shift>,
    n_edits: i64,
    internal_stops: i64,
    derived: Option<&'static str>,
    copy_number: usize,
    repeat_of: Option<String>,
    repeat_copy_of: Option<usize>,
    introns_absent: Option<String>,
}

fn copy_attrs(c: &Copy) -> Vec<(&'static str, Option<String>)> {
    let mut a = vec![
        ("copy_number", Some(c.copy_number.to_string())),
        ("model_coverage", c.coverage.map(|x| fixed(x, 2))),
        ("partial", c.partial.then(|| "true".to_string())),
        ("repeat_of", c.repeat_of.clone()),
        ("introns_absent", c.introns_absent.clone()),
    ];
    if let Some(d) = c.derived {
        a.push((d, Some("true".into())));
    }
    a
}

fn line(cols: &[&str]) -> String {
    cols.join("\t")
}

/// emit_rna_gene: gene -> tRNA/rRNA, plus exon rows when the RNA is split by an intron.
fn emit_rna_gene(lines: &mut Vec<String>, gene: &str, suffix: &str, c: &Copy, feature: &str) {
    let chain = &c.loci;
    let (gid, fid) = (format!("gene-{gene}{suffix}"), format!("{}-{gene}{suffix}", feature.to_lowercase()));
    let mut tools: Vec<&str> = chain.iter().flat_map(|l| l.hits.iter().map(|h| h.source.as_str())).collect();
    tools.sort();
    tools.dedup();
    let (contig, strand) = (chain[0].contig.as_str(), chain[0].strand.as_str());
    let start = (chain.iter().map(|l| l.start).min().unwrap() + 1).to_string();
    let end = chain.iter().map(|l| l.end).max().unwrap().to_string();
    let score = fixed(c.score, 3);
    let mut a = vec![("ID", Some(gid.clone())), ("Name", Some(gene.to_string())), ("annotation_tier", Some("raw".into()))];
    a.extend(copy_attrs(c));
    a.push(("tool_support", Some(tools.join("+"))));
    lines.push(line(&[contig, "gff_export", "gene", &start, &end, &score, strand, ".", &attrs(&a)]));
    let n_exons = (chain.len() > 1).then(|| chain.len().to_string());
    let a = [("ID", Some(fid.clone())), ("Parent", Some(gid)), ("Name", Some(gene.to_string())), ("n_exons", n_exons)];
    lines.push(line(&[contig, "gff_export", feature, &start, &end, &score, strand, ".", &attrs(&a)]));
    if chain.len() > 1 {
        for (k, l) in chain.iter().enumerate() {
            let k = k + 1;
            let a = [("ID", Some(format!("exon-{gene}{suffix}-{k}"))), ("Parent", Some(fid.clone())), ("exon_number", Some(k.to_string()))];
            lines.push(line(&[contig, "gff_export", "exon", &(l.start + 1).to_string(), &l.end.to_string(), &fixed(l.score, 3), strand, ".", &attrs(&a)]));
        }
    }
}

/// emit_protein_coding_gene: gene -> mRNA -> CDS rows sharing one ID (one gene/mRNA row per
/// contig a trans-spliced gene's exons sit on), with sequence_alteration and frameshift
/// children. A part's own phase (trans_splicing's) wins; otherwise raw cis-spliced models take it
/// from the exon lengths before it (`phase_from_lengths`), and editing's single exons are 0.
fn emit_protein_coding_gene(lines: &mut Vec<String>, gene: &str, suffix: &str, tier: &str, c: &Copy, parts: &[Part], phase_from_lengths: bool) {
    let mut strands: Vec<&str> = parts.iter().map(|p| p.strand.as_str()).collect();
    strands.sort();
    strands.dedup();
    let gene_strand = if strands.len() == 1 { strands[0] } else { "." };
    let exception = c.junctions.iter().any(|j| j != "cis").then(|| "trans-splicing".to_string());
    let (gid, mid, cid) = (format!("gene-{gene}{suffix}"), format!("mRNA-{gene}{suffix}"), format!("cds-{gene}{suffix}"));
    let approximate = phase_from_lengths && parts.len() > 1;
    let gene_score = fixed(c.score, 3);
    let mut contigs: Vec<&str> = Vec::new();
    for p in parts {
        if !contigs.contains(&p.contig.as_str()) {
            contigs.push(&p.contig);
        }
    }
    for contig in contigs {
        let cparts: Vec<&Part> = parts.iter().filter(|p| p.contig == contig).collect();
        let start = (cparts.iter().map(|p| p.start).min().unwrap() + 1).to_string();
        let end = cparts.iter().map(|p| p.end).max().unwrap().to_string();
        let mut a = vec![("ID", Some(gid.clone())), ("Name", Some(gene.to_string())), ("annotation_tier", Some(tier.to_string())), ("exception", exception.clone())];
        a.extend(copy_attrs(c));
        lines.push(line(&[contig, "gff_export", "gene", &start, &end, &gene_score, gene_strand, ".", &attrs(&a)]));
        let a = [
            ("ID", Some(mid.clone())),
            ("Parent", Some(gid.clone())),
            ("Name", Some(gene.to_string())),
            ("n_exons", Some(parts.len().to_string())),
            ("n_edits", Some(c.n_edits.to_string())),
            ("n_frameshifts", (!c.frameshifts.is_empty()).then(|| c.frameshifts.len().to_string())),
            ("n_internal_stops", (c.internal_stops != 0).then(|| c.internal_stops.to_string())),
            ("exon_boundaries", approximate.then(|| "approximate".to_string())),
            ("junctions", (!c.junctions.is_empty()).then(|| c.junctions.join(","))),
            ("exception", exception.clone()),
        ];
        lines.push(line(&[contig, "gff_export", "mRNA", &start, &end, &gene_score, gene_strand, ".", &attrs(&a)]));
    }
    let mut upstream = 0i64;
    for p in parts {
        let phase = match p.phase {
            Some(ph) => ph,
            None if phase_from_lengths => (3 - upstream % 3) % 3,
            None => 0,
        };
        upstream += p.end - p.start;
        let a = [("ID", Some(cid.clone())), ("Parent", Some(mid.clone())), ("exon_number", Some(p.exon_number.to_string()))];
        lines.push(line(&[&p.contig, "gff_export", "CDS", &(p.start + 1).to_string(), &p.end.to_string(), &fixed(p.score, 3), &p.strand, &phase.to_string(), &attrs(&a)]));
    }
    // {exon_number: part}: a later part of the same number wins, as in a dict
    let exon = |slot: Option<i64>| slot.and_then(|s| parts.iter().rev().find(|p| p.exon_number == s)).unwrap_or(&parts[0]);
    for (i, e) in c.edits.iter().enumerate() {
        let p = exon(e.slot);
        let pos = (e.pos + 1).to_string();
        let reverse = e.edit.as_deref() == Some("U>C");
        let a = [
            ("ID", Some(format!("sa-{gene}{suffix}-{}", i + 1))),
            ("Parent", Some(cid.clone())),
            ("edited_from", Some(if reverse { "T" } else { "C" }.to_string())),
            ("edited_to", Some(if reverse { "C" } else { "T" }.to_string())),
            ("resulting_aa", Some(e.aa.clone().unwrap_or_else(|| "nan".into()))),
        ];
        lines.push(line(&[&p.contig, "gff_export", "sequence_alteration", &pos, &pos, ".", &p.strand, ".", &attrs(&a)]));
    }
    for (i, f) in c.frameshifts.iter().enumerate() {
        let p = exon(f.slot);
        let a = [
            ("ID", Some(format!("fs-{gene}{suffix}-{}", i + 1))),
            ("Parent", Some(cid.clone())),
            ("n_bases", Some(f.n_bases.to_string())),
            ("window", window_attr(f)),
            // one the gene is not read through
            ("near_end", f.near_end.then(|| "true".to_string())),
        ];
        lines.push(line(&[&p.contig, "gff_export", "frameshift", &(f.start + 1).to_string(), &f.end.to_string(), ".", &p.strand, ".", &attrs(&a)]));
    }
}

/// junction_labels: one gene's transsplice junctions in exon order: cis, trans, or other_contig
/// (a junction between contigs, which transsplice calls trans with gap_bp -1).
fn junction_labels(t: &Frame, rows: &[usize]) -> Vec<String> {
    let mut rows = rows.to_vec();
    rows.sort_by_key(|&r| int(t, r, "from_slot"));
    rows.iter()
        .map(|&r| {
            let kind = text(t, r, "kind");
            if kind == "trans" && int(t, r, "gap_bp").unwrap_or(0) < 0 { "other_contig".into() } else { kind.to_string() }
        })
        .collect()
}

/// across_origin: a gene's exons on one circular contig either side of its origin: the ones
/// after the origin moved on by `length`, so the gene reads start <= end with its end past the
/// length. Returns the exon numbers moved (none when the widest gap is not the one round the
/// origin).
fn across_origin(parts: &mut [Part], length: i64) -> HashSet<i64> {
    let mut order: Vec<&Part> = parts.iter().collect();
    order.sort_by_key(|p| p.start);
    if order.len() < 2 {
        return HashSet::new();
    }
    // Python's max over (gap, k): the widest gap, the last of equal ones
    let (widest, i) = (0..order.len() - 1).map(|k| (order[k + 1].start - order[k].end, k)).max().unwrap();
    if widest <= length - order[order.len() - 1].end + order[0].start {
        return HashSet::new();
    }
    let moved: HashSet<i64> = order[..=i].iter().map(|p| p.exon_number).collect();
    for p in parts.iter_mut().filter(|p| moved.contains(&p.exon_number)) {
        p.start += length;
        p.end += length;
    }
    moved
}

fn overlaps(a: (&str, i64, i64), b: (&str, i64, i64)) -> bool {
    a.0 == b.0 && a.1 < b.2 && b.1 < a.2
}

/// join_absent_introns: a reconstruction's consecutive exons that abut, or overlap by whole
/// codons, on one contig and strand, joined `cis`, are one exon (the template's intron between
/// them is absent in this species): they become one, their edits and frameshifts with it, and the
/// gene says `introns_absent=2-3`. Returns how many pairs were joined.
fn join_absent_introns(c: &mut Copy) -> usize {
    let mut parts = c.parts.clone();
    parts.sort_by_key(|p| p.exon_number);
    if c.junctions.len() + 1 != parts.len() {
        return 0;
    }
    let (mut out, mut kept, mut alias, mut absent) = (vec![parts[0].clone()], Vec::new(), HashMap::new(), Vec::new());
    for k in 1..parts.len() {
        let (a, b) = (out.last().unwrap().clone(), &parts[k]);
        let shared = a.end.min(b.end) - a.start.max(b.start);
        if a.contig == b.contig && a.strand == b.strand && shared >= 0 && shared % 3 == 0 && c.junctions[k - 1] == "cis" {
            *out.last_mut().unwrap() = Part { start: a.start.min(b.start), end: a.end.max(b.end), score: a.score + b.score, ..a.clone() };
            alias.insert(b.exon_number, a.exon_number);
            absent.push(format!("{}-{}", parts[k - 1].exon_number, b.exon_number));
        } else {
            out.push(b.clone());
            kept.push(c.junctions[k - 1].clone());
        }
    }
    if absent.is_empty() {
        return 0;
    }
    let moved = |s: Option<i64>| s.map(|s| alias.get(&s).copied().unwrap_or(s));
    for e in &mut c.edits {
        e.slot = moved(e.slot);
    }
    for f in &mut c.frameshifts {
        f.slot = moved(f.slot);
    }
    c.parts = out;
    c.junctions = kept;
    c.introns_absent = Some(absent.join(","));
    absent.len()
}

/// COMPLEMENT then reversed: A, C, G, T and N complemented, anything else kept.
fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// occurrences: 0-based starts of every (possibly overlapping) occurrence of `sub` in `seq`.
fn occurrences(seq: &[u8], sub: &[u8]) -> Vec<i64> {
    if sub.is_empty() || sub.len() > seq.len() {
        return Vec::new();
    }
    seq.windows(sub.len()).enumerate().filter(|(_, w)| *w == sub).map(|(i, _)| i as i64).collect()
}

/// Python's `s[lo:hi]` of a sequence (clamped).
fn slice(s: &[u8], lo: i64, hi: i64) -> &[u8] {
    let n = s.len() as i64;
    let (lo, hi) = (lo.clamp(0, n) as usize, hi.clamp(0, n) as usize);
    if lo < hi { &s[lo..hi] } else { &[] }
}

/// repeat_copies: the reconstruction written again where a raw copy of it was called on an exact
/// duplicate of its sequence (the second inverted-repeat copy of plastid ndhB and rpl2, the
/// second set of rps12's exons 2-3, a gene in an exact mitochondrial repeat). Each block of its
/// cis-joined exons with an exact duplicate, forward or reverse-complemented, overlapping the raw
/// copy is mapped there with its edits and frameshifts; a block with none is shared if
/// `share_blocks` (plastids). Returns (index of the raw copy in `raw`, the reconstruction there).
fn repeat_copies(rec: &Copy, raw: &[Copy], seqs: &HashMap<String, Vec<u8>>, share_blocks: bool) -> Vec<(usize, Copy)> {
    let parts = &rec.parts;
    if seqs.is_empty() || parts.iter().any(|p| !seqs.contains_key(&p.contig)) {
        return Vec::new();
    }
    // past the end of a circular contig the sequence goes on from its start
    let mut ext: HashMap<&str, Vec<u8>> = HashMap::new();
    for (c, q) in seqs {
        let reach = parts.iter().filter(|p| &p.contig == c).map(|p| p.end).max().unwrap_or(0);
        let more = (reach - q.len() as i64).max(0);
        let mut s = q.clone();
        s.extend_from_slice(slice(q, 0, more));
        ext.insert(c, s);
    }
    let mut order: Vec<usize> = (0..parts.len()).collect();
    order.sort_by_key(|&i| parts[i].exon_number);
    let mut blocks: Vec<Vec<usize>> = Vec::new();
    for (k, &i) in order.iter().enumerate() {
        let joined = k > 0 && k - 1 < rec.junctions.len() && rec.junctions[k - 1] == "cis";
        match blocks.last_mut() {
            Some(b) if joined && parts[i].contig == parts[b[0]].contig => b.push(i),
            _ => blocks.push(vec![i]),
        }
    }
    let mut out = Vec::new();
    for (ci, c) in raw.iter().enumerate() {
        // part index -> (target contig, lo, hi, where, reverse)
        let mut maps: HashMap<usize, (String, i64, i64, i64, bool)> = HashMap::new();
        // a raw copy's loci are on one contig (chain_exons), so Python's set has one element
        let mut targets: Vec<&str> = Vec::new();
        for l in &c.loci {
            if ext.contains_key(l.contig.as_str()) && !targets.contains(&l.contig.as_str()) {
                targets.push(&l.contig);
            }
        }
        for block in &blocks {
            let contig = parts[block[0]].contig.as_str();
            let lo = block.iter().map(|&i| parts[i].start).min().unwrap();
            let hi = block.iter().map(|&i| parts[i].end).max().unwrap();
            let span = slice(&ext[contig], lo, hi);
            if hi - lo < 50 || span.contains(&b'N') {
                continue;
            }
            for &target in &targets {
                let seq = &ext[target];
                let mut hits: Vec<(i64, bool)> = occurrences(seq, span).into_iter().filter(|&q| !(target == contig && q == lo)).map(|q| (q, false)).collect();
                hits.extend(occurrences(seq, &revcomp(span)).into_iter().map(|q| (q, true)));
                for (q, reverse) in hits {
                    if c.loci.iter().any(|l| l.contig == target && l.start < q + (hi - lo) && q < l.end) {
                        for &i in block {
                            maps.insert(i, (target.to_string(), lo, hi, q, reverse));
                        }
                        break;
                    }
                }
                if block.iter().any(|i| maps.contains_key(i)) {
                    break;
                }
            }
        }
        if maps.is_empty() || (!share_blocks && maps.len() < parts.len()) {
            continue;
        }
        let interval = |i: usize, s: i64, e: i64| -> (String, i64, i64) {
            let (t, lo, hi, q, rev) = &maps[&i];
            if *rev { (t.clone(), q + hi - e, q + hi - s) } else { (t.clone(), q + s - lo, q + e - lo) }
        };
        let point = |i: usize, x: i64| -> i64 {
            let (_, lo, hi, q, rev) = &maps[&i];
            if *rev { q + hi - 1 - x } else { q + x - lo }
        };
        // {exon_number: part index}: a later part of the same number wins
        let slot_of: HashMap<i64, usize> = (0..parts.len()).map(|i| (parts[i].exon_number, i)).collect();
        let new_parts = parts
            .iter()
            .enumerate()
            .map(|(i, p)| {
                if !maps.contains_key(&i) {
                    return p.clone();
                }
                let (t, a, b) = interval(i, p.start, p.end);
                let strand = if maps[&i].4 {
                    match p.strand.as_str() {
                        "+" => "-".to_string(),
                        "-" => "+".to_string(),
                        s => s.to_string(),
                    }
                } else {
                    p.strand.clone()
                };
                Part { contig: t, start: a, end: b, strand, ..p.clone() }
            })
            .collect();
        let moved = |slot: Option<i64>| slot.and_then(|s| slot_of.get(&s).copied()).filter(|i| maps.contains_key(i));
        let edits = rec.edits.iter().map(|e| match moved(e.slot) {
            Some(i) => Edit { pos: point(i, e.pos), ..e.clone() },
            None => e.clone(),
        });
        let shifts = rec.frameshifts.iter().map(|f| match moved(f.slot) {
            Some(i) => {
                let (_, a, b) = interval(i, f.start, f.end);
                let window = match f.window {
                    (Some(ws), Some(we)) => {
                        let (_, x, y) = interval(i, ws, we);
                        (Some(x), Some(y))
                    }
                    w => w,
                };
                Shift { start: a, end: b, window, ..f.clone() }
            }
            None => f.clone(),
        });
        out.push((ci, Copy { parts: new_parts, edits: edits.collect(), frameshifts: shifts.collect(), repeat_copy_of: Some(rec.id), ..rec.clone() }));
    }
    out
}

/// The tables one assembly's GFF is built from (each restricted to its species and organelle).
struct Tables {
    editing_calls: Frame,
    editing_edits: Frame,
    ts_genes: Frame,
    ts_exons: Frame,
    ts_edits: Frame,
    shifts: Frame,
    ts_shifts: Frame,
    ts_junctions: Frame,
}

fn rows_of(t: &Frame, gene: &str) -> Vec<usize> {
    (0..t.len()).filter(|&r| t.get(r, "gene") == Some(gene)).collect()
}

fn edit_of(t: &Frame, r: usize) -> Edit {
    Edit { pos: int(t, r, "genomic_pos").unwrap_or(0), slot: int(t, r, "slot"), edit: t.get(r, "edit").map(str::to_string), aa: t.get(r, "resulting_aa").map(str::to_string) }
}

fn shift_of(t: &Frame, r: usize) -> Shift {
    Shift {
        start: int(t, r, "start").unwrap_or(0),
        end: int(t, r, "end").unwrap_or(0),
        n_bases: int(t, r, "n_bases").unwrap_or(0),
        slot: int(t, r, "slot"),
        window: (int(t, r, "window_start"), int(t, r, "window_end")),
        near_end: is_true(t, r, "near_end"),
    }
}

/// What build_species_gff needs besides the tables.
struct Ctx<'a> {
    organelle: &'a str,
    expected: &'a HashMap<(String, String), f64>,
    /// lengths of the circular contigs
    circular: HashMap<String, i64>,
    /// call keys of the other organelle's DNA
    foreign: HashSet<String>,
    seqs: HashMap<String, Vec<u8>>,
}

/// build_species_gff: one assembly's feature lines, sorted by contig and start.
fn build_species_gff(hits: Vec<Hit>, t: &Tables, cx: &Ctx, stats: &mut BTreeMap<String, usize>) -> Vec<String> {
    let organelle = cx.organelle;
    let mut lines = Vec::new();
    let mut next_id = 0usize;
    let mut new_id = || {
        next_id += 1;
        next_id
    };
    // the tRNA hits resolved (pd.concat: the others first), then groupby("gene"): by name
    let (trna, other): (Vec<Hit>, Vec<Hit>) = hits.into_iter().partition(|h| h.gene.starts_with("trn"));
    let mut by_gene: BTreeMap<String, Vec<Hit>> = BTreeMap::new();
    for h in other.into_iter().chain(resolve_trna_identity(&trna)) {
        by_gene.entry(h.gene.clone()).or_default().push(h);
    }
    let reconstructed: Vec<&str> = if organelle == "mito" { splicing::mito_spliced(None) } else { splicing::PLASTID_SPLICED.to_vec() };
    let derived_name = if organelle == "mito" { "plastid_derived" } else { "mito_derived" };
    for (gene, gh) in &by_gene {
        let loci = collapse_hits(gh);
        let is_rna = gene.starts_with("trn") || gene.starts_with("rrn");
        let models = if gene.starts_with("rrn") { loci.into_iter().map(|l| vec![l]).collect() } else { chain_exons(loci, organelle) };
        let expected = cx.expected.get(&(organelle.to_string(), gene.clone())).copied();
        let mut copies: Vec<Copy> = models
            .into_iter()
            .map(|m| {
                let coverage = model_coverage(&m, expected);
                Copy {
                    id: new_id(),
                    score: pyfmt::py_sum(m.iter().map(|l| l.score)),
                    partial: coverage.is_some_and(|c| c < PARTIAL_COVERAGE),
                    coverage,
                    loci: m,
                    ..Default::default()
                }
            })
            .collect();
        if gene.starts_with("trn") {
            // the strongest locus always stays; further copies need both tools' support
            copies.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap());
            let n = copies.len();
            let mut kept = copies.drain(..1.min(n)).collect::<Vec<_>>();
            kept.extend(copies.into_iter().filter(trna_supported));
            *stats.entry("trna_copies_unsupported_dropped".into()).or_default() += n - kept.len();
            copies = kept;
        }

        // corrections come first and claim the loci they were computed on
        let mut corrected: Vec<Copy> = Vec::new();
        if reconstructed.contains(&gene.as_str()) {
            let mut g = rows_of(&t.ts_genes, gene);
            // a plastid reconstruction is used only when complete
            if organelle == "pltd" && !g.is_empty() && !is_true(&t.ts_genes, g[0], "complete") {
                *stats.entry("plastid_reconstruction_incomplete_kept_raw".into()).or_default() += 1;
                g.clear();
            }
            if let Some(&g0) = g.first()
                && int(&t.ts_genes, g0, "n_filled").unwrap_or(0) >= 1
            {
                let ex = &t.ts_exons;
                let mut rows = rows_of(ex, gene);
                rows.sort_by_key(|&r| int(ex, r, "slot"));
                let mut parts: Vec<Part> = rows
                    .iter()
                    .map(|&r| Part {
                        contig: text(ex, r, "contig").to_string(),
                        start: int(ex, r, "start").unwrap_or(0),
                        end: int(ex, r, "end").unwrap_or(0),
                        strand: text(ex, r, "strand").to_string(),
                        score: num(ex, r, "score").unwrap_or(f64::NAN),
                        exon_number: int(ex, r, "slot").unwrap_or(0),
                        // transsplice >= 0.2.0 reports each exon's CDS phase
                        phase: int(ex, r, "phase"),
                    })
                    .collect();
                let claims = |c: &Copy| c.loci.iter().any(|l| parts.iter().any(|p| overlaps((&l.contig, l.start, l.end), (&p.contig, p.start, p.end))));
                let claimed: Vec<usize> = (0..copies.len()).filter(|&i| claims(&copies[i])).collect();
                let raw_loci: Vec<&Locus> = copies.iter().flat_map(|c| &c.loci).collect();
                let inconsistent = splicing::CIS_SPLICED_MITO.contains(&gene.as_str())
                    && !parts.iter().all(|p| {
                        raw_loci.iter().any(|l| {
                            overlaps((&l.contig, l.start, l.end), (&p.contig, p.start, p.end))
                                && p.start >= l.start - CIS_MAX_EXTENSION
                                && p.end <= l.end + CIS_MAX_EXTENSION
                        })
                    });
                let use_it = if inconsistent {
                    *stats.entry("cis_reconstruction_rejected_inconsistent_with_hits".into()).or_default() += 1;
                    false
                } else if claimed.iter().any(|&i| copies[i].loci.len() > parts.len()) {
                    // a cis model with more exons beats a reconstruction that filled fewer slots
                    *stats.entry("reconstruction_superseded_by_cis_model".into()).or_default() += 1;
                    false
                } else {
                    let mut i = 0;
                    copies.retain(|_| {
                        i += 1;
                        !claimed.contains(&(i - 1))
                    });
                    true
                };
                if use_it {
                    let junctions = junction_labels(&t.ts_junctions, &rows_of(&t.ts_junctions, gene));
                    let mut edits: Vec<Edit> = rows_of(&t.ts_edits, gene).into_iter().map(|r| edit_of(&t.ts_edits, r)).collect();
                    let mut shifts: Vec<Shift> = rows_of(&t.ts_shifts, gene).into_iter().map(|r| shift_of(&t.ts_shifts, r)).collect();
                    let one_contig = parts.iter().all(|p| p.contig == parts[0].contig);
                    if parts.len() > 1 && one_contig && !junctions.is_empty() && junctions.iter().all(|j| j == "cis")
                        && let Some(&length) = cx.circular.get(&parts[0].contig)
                        && length != 0
                    {
                        let moved = across_origin(&mut parts, length);
                        if !moved.is_empty() {
                            *stats.entry("reconstruction_across_origin".into()).or_default() += 1;
                            let on = |s: Option<i64>| s.is_some_and(|s| moved.contains(&s));
                            for e in edits.iter_mut().filter(|e| on(e.slot)) {
                                e.pos += length;
                            }
                            for f in shifts.iter_mut().filter(|f| on(f.slot)) {
                                f.start += length;
                                f.end += length;
                                f.window = (f.window.0.map(|x| x + length), f.window.1.map(|x| x + length));
                            }
                        }
                    }
                    if junctions.iter().any(|j| j != "cis") {
                        *stats.entry("reconstruction_not_cis".into()).or_default() += 1;
                    }
                    let rec = Copy {
                        id: new_id(),
                        tier: Some("reconstructed"),
                        parts,
                        junctions,
                        edits,
                        frameshifts: shifts,
                        score: num(&t.ts_genes, g0, "whole_gene_score").unwrap_or(f64::NAN),
                        n_edits: int(&t.ts_genes, g0, "whole_gene_n_edits").unwrap_or(0),
                        derived: cx.foreign.contains(gene.as_str()).then_some(derived_name),
                        ..Default::default()
                    };
                    let again = repeat_copies(&rec, &copies, &cx.seqs, organelle == "pltd");
                    corrected.push(rec);
                    let taken: HashSet<usize> = again.iter().map(|(i, _)| *i).collect();
                    for (_, mut c) in again {
                        c.id = new_id();
                        corrected.push(c);
                        *stats.entry("reconstruction_written_on_repeat_copy".into()).or_default() += 1;
                    }
                    let mut i = 0;
                    copies.retain(|_| {
                        i += 1;
                        !taken.contains(&(i - 1))
                    });
                }
            }
        }
        let e_rows = rows_of(&t.editing_calls, gene);
        if corrected.is_empty() && !e_rows.is_empty() {
            let ec = &t.editing_calls;
            // sort_values("score", ascending=False): equal scores (inverted-repeat copies) keep
            // their order, as numpy's sort of so few values does
            let mut calls = e_rows;
            calls.sort_by(|&a, &b| num(ec, b, "score").partial_cmp(&num(ec, a, "score")).unwrap());
            let ed_rows = rows_of(&t.editing_edits, gene);
            let fs_rows = rows_of(&t.shifts, gene);
            for r in calls {
                let (contig, hs, he) = (text(ec, r, "contig"), int(ec, r, "hit_start").unwrap_or(0), int(ec, r, "hit_end").unwrap_or(0));
                let same = |t: &Frame, rows: &[usize]| -> Vec<usize> {
                    rows.iter().copied().filter(|&x| t.get(x, "contig") == Some(contig) && int(t, x, "hit_start") == Some(hs) && int(t, x, "hit_end") == Some(he)).collect()
                };
                // the copy holding the hit editing corrected
                let target = copies.iter().position(|c| c.loci.iter().any(|l| l.contig == contig && l.start <= hs && he <= l.end));
                match target {
                    Some(ti) if copies[ti].loci.len() == 1 => {
                        let target = copies.remove(ti);
                        let l = &target.loci[0];
                        let (cs, ce) = (int(ec, r, "corrected_start").unwrap_or(0), int(ec, r, "corrected_end").unwrap_or(0));
                        let score = num(ec, r, "score").unwrap_or(f64::NAN);
                        let key = foreign::call_key(gene, Some((contig, cs, ce)));
                        corrected.push(Copy {
                            id: new_id(),
                            tier: Some("edited"),
                            score,
                            n_edits: int(ec, r, "n_edits").unwrap_or(0),
                            parts: vec![Part { contig: l.contig.clone(), start: cs, end: ce, strand: l.strand.clone(), score, exon_number: 1, phase: None }],
                            edits: same(&t.editing_edits, &ed_rows).into_iter().map(|x| edit_of(&t.editing_edits, x)).collect(),
                            frameshifts: same(&t.shifts, &fs_rows).into_iter().map(|x| shift_of(&t.shifts, x)).collect(),
                            internal_stops: int(ec, r, "n_internal_stops").unwrap_or(0),
                            coverage: target.coverage,
                            partial: target.partial,
                            derived: cx.foreign.contains(&key).then_some(derived_name),
                            ..Default::default()
                        });
                    }
                    // an ORF search over one exon of a cis-spliced gene can't correct the gene's
                    // boundaries: the multi-exon model stays raw
                    Some(_) => *stats.entry("editing_skipped_multi_exon".into()).or_default() += 1,
                    None => {}
                }
            }
            corrected.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap());
        }

        copies.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap());
        let mut ordered: Vec<Copy> = corrected.into_iter().chain(copies).collect();
        let n_full = ordered.iter().filter(|c| !c.partial).count();
        let suffix_of = |i: usize| if i == 1 { String::new() } else { format!("-{i}") };
        let suffixes: HashMap<usize, String> = ordered.iter().enumerate().map(|(i, c)| (c.id, suffix_of(i + 1))).collect();
        for (i, c) in ordered.iter_mut().enumerate() {
            c.copy_number = n_full;
            let suffix = suffix_of(i + 1);
            if let Some(of) = c.repeat_copy_of {
                c.repeat_of = Some(format!("gene-{gene}{}", suffixes[&of]));
            }
            *stats.entry("copies".into()).or_default() += 1;
            *stats.entry("partial_copies".into()).or_default() += c.partial as usize;
            if is_rna {
                emit_rna_gene(&mut lines, gene, &suffix, c, if gene.starts_with("trn") { "tRNA" } else { "rRNA" });
                continue;
            }
            if c.tier == Some("reconstructed") {
                *stats.entry("reconstruction_introns_absent".into()).or_default() += join_absent_introns(c);
            }
            if let Some(tier) = c.tier {
                let parts = c.parts.clone();
                emit_protein_coding_gene(&mut lines, gene, &suffix, tier, c, &parts, false);
                *stats.entry(tier.into()).or_default() += 1;
                *stats.entry("frameshifts".into()).or_default() += c.frameshifts.len();
                continue;
            }
            let parts: Vec<Part> = c
                .loci
                .iter()
                .enumerate()
                .map(|(k, l)| Part { contig: l.contig.clone(), start: l.start, end: l.end, strand: l.strand.clone(), score: l.score, exon_number: k as i64 + 1, phase: None })
                .collect();
            c.n_edits = 0;
            emit_protein_coding_gene(&mut lines, gene, &suffix, "raw", c, &parts, true);
            *stats.entry("raw".into()).or_default() += 1;
            *stats.entry("multi_exon_raw".into()).or_default() += (parts.len() > 1) as usize;
        }
    }
    sort_lines(&mut lines);
    lines
}

/// Lines sorted (stably) by seqid, then start.
fn sort_lines(lines: &mut [String]) {
    lines.sort_by(|a, b| {
        let key = |l: &str| (l.split('\t').next().unwrap().to_string(), unitig::start_of(l));
        key(a).cmp(&key(b))
    });
}

/// transfer_lines: one `biological_region` per row of organelle_transfers.tsv for one assembly
/// (poa run --cross-search / --cross-align): the other organelle's genes found here, and
/// stretches the two genomes share.
fn transfer_lines(t: &Frame, rows: &[usize]) -> Vec<String> {
    let mut rows = rows.to_vec();
    // sort_values(["contig", "start", "method"], kind="stable")
    rows.sort_by(|&a, &b| {
        (text(t, a, "contig"), num(t, a, "start").unwrap_or(f64::NAN), text(t, a, "method"))
            .partial_cmp(&(text(t, b, "contig"), num(t, b, "start").unwrap_or(f64::NAN), text(t, b, "method")))
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let opt = |r: usize, c: &str, f: &dyn Fn(f64) -> String| num(t, r, c).map(f).unwrap_or_else(|| "nan".into());
    rows.iter()
        .enumerate()
        .map(|(i, &r)| {
            let other = if text(t, r, "other_organelle") == "pltd" { "plastid" } else { "mito" };
            let method = text(t, r, "method");
            let name = text(t, r, "name");
            let mut a = vec![("ID".to_string(), Some(format!("transfer-{}", i + 1)))];
            let (score, strand);
            if method == "cross_search" {
                a.extend([
                    ("Name".to_string(), Some(format!("{other} {name}"))),
                    (format!("{other}_derived"), Some("true".to_string())),
                    ("method".to_string(), Some(method.to_string())),
                    ("target_name".to_string(), Some(name.to_string())),
                    ("model_coverage".to_string(), num(t, r, "coverage").map(|x| fixed(x, 2))),
                    ("e_value".to_string(), Some(opt(r, "e_value", &|x| sci(x, 2)))),
                    ("own_best_score".to_string(), Some(opt(r, "own_best_score", &|x| fixed(x, 1)))),
                ]);
                score = opt(r, "score", &|x| fixed(x, 1));
                strand = text(t, r, "strand").to_string();
            } else {
                a.extend([
                    ("Name".to_string(), Some(name.to_string())),
                    ("shared_with".to_string(), Some(text(t, r, "other_organelle").to_string())),
                    ("method".to_string(), Some(method.to_string())),
                    (
                        "other_region".to_string(),
                        Some(format!("{}:{}-{}", text(t, r, "other_contig"), int(t, r, "other_start").unwrap_or(0) + 1, int(t, r, "other_end").unwrap_or(0))),
                    ),
                    ("orientation".to_string(), Some(if text(t, r, "strand") == "+" { "same" } else { "reverse" }.to_string())),
                    ("identity".to_string(), Some(opt(r, "identity", &|x| fixed(x, 3)))),
                    ("aligned_bp".to_string(), Some(int(t, r, "aligned_bp").unwrap_or(0).to_string())),
                ]);
                score = ".".into();
                strand = ".".into();
            }
            let pairs: Vec<(&str, Option<String>)> = a.iter().map(|(k, v)| (k.as_str(), v.clone())).collect();
            let (start, end) = ((int(t, r, "start").unwrap_or(0) + 1).to_string(), int(t, r, "end").unwrap_or(0).to_string());
            line(&[text(t, r, "contig"), "gff_export", "biological_region", &start, &end, &score, &strand, ".", &attrs(&pairs)])
        })
        .collect()
}

/// A table of the analysis, or one with `columns` and no rows if it isn't there yet.
fn load(path: &Path, columns: &[&str]) -> Result<Frame> {
    if path.exists() { Frame::read_tsv(path) } else { Ok(Frame::new(columns)) }
}

/// The rows of a table for one species and organelle.
fn subset(t: &Frame, sp: &str, org: &str) -> Frame {
    t.filter(|r| t.get(r, "species") == Some(sp) && t.get(r, "organelle") == Some(org))
}

fn hits_of(raw: &Frame) -> Vec<(String, String, Hit)> {
    let has_source = raw.idx("source").is_some();
    (0..raw.len())
        .map(|r| {
            let h = Hit {
                contig: text(raw, r, "contig_id").to_string(),
                start: int(raw, r, "start").unwrap_or(0),
                end: int(raw, r, "end").unwrap_or(0),
                gene: text(raw, r, "gene").to_string(),
                score: num(raw, r, "score").unwrap_or(f64::NAN),
                strand: text(raw, r, "strand").to_string(),
                source: if has_source { text(raw, r, "source").to_string() } else { "oatkDB".into() },
                hmm_from: num(raw, r, "hmm_from"),
                hmm_to: num(raw, r, "hmm_to"),
            };
            (text(raw, r, "species").to_string(), text(raw, r, "organelle").to_string(), h)
        })
        .collect()
}

/// build_gff: the contig-level (and, with a unitig map, unitig-level) GFF3 of every assembly
/// under the data root. `gene_calls`: the raw calls (default: the data root's
/// denovo_annotation/results/gene_calls.tsv). GFFs of assemblies no longer annotated are
/// removed.
pub fn run(root: &Path, organelles: &[String], gene_calls: Option<&Path>) -> Result<()> {
    species::check_organelles(organelles)?;
    let analysis = root.join("analysis");
    let raw_path: PathBuf = gene_calls.map(Path::to_path_buf).unwrap_or_else(|| analysis.join("denovo_annotation/results/gene_calls.tsv"));
    if !raw_path.exists() {
        bail!("missing {} - run denovo_annotation/src/04_build_gene_calls.py first (or pass --gene-calls)", raw_path.display());
    }
    let raw = Frame::read_tsv(&raw_path)?;
    if raw.idx("source").is_none() {
        eprintln!(
            "[warn] {} has no source/hmm_from/hmm_to/model_len columns - re-run denovo_annotation/src/04_build_gene_calls.py",
            raw_path.display()
        );
    }
    let all_hits = hits_of(&raw);
    let tables = [
        ("editing/results/edited_gene_calls.tsv", &["species", "organelle", "gene", "corrected_start", "corrected_end", "score", "n_edits"][..]),
        ("editing/results/predicted_edits.tsv", &["species", "organelle", "gene", "genomic_pos", "resulting_aa"]),
        ("trans_splicing/results/reconstructed_genes.tsv", &["species", "organelle", "gene", "n_filled", "complete", "whole_gene_score", "whole_gene_n_edits"]),
        ("trans_splicing/results/reconstructed_exons.tsv", &["species", "organelle", "gene", "slot", "contig", "start", "end", "strand", "score"]),
        ("trans_splicing/results/reconstructed_edits.tsv", &["species", "organelle", "gene", "slot", "genomic_pos", "resulting_aa"]),
        ("editing/results/frameshifts.tsv", &["species", "organelle", "gene", "contig", "hit_start", "hit_end", "start", "end", "n_bases"]),
        ("trans_splicing/results/reconstructed_frameshifts.tsv", &["species", "organelle", "gene", "slot", "contig", "start", "end", "n_bases"]),
        ("trans_splicing/results/reconstructed_junctions.tsv", &["species", "organelle", "gene", "from_slot", "to_slot", "kind", "gap_bp"]),
    ];
    let loaded: Vec<Frame> = tables.iter().map(|(p, cols)| load(&analysis.join(p), cols)).collect::<Result<_>>()?;
    let out_dir = analysis.join("gff_export/results");
    let unitig_dir = out_dir.join("unitig");
    fs::create_dir_all(&unitig_dir).with_context(|| format!("creating {}", unitig_dir.display()))?;
    // poa run --cross-search / --cross-align (denovo_annotation/transfers.py)
    let transfers = load(&analysis.join("denovo_annotation/results/organelle_transfers.tsv"), &["species", "organelle"])?;
    let expected = expected_model_spans(&all_hits);
    let mut stats: BTreeMap<String, usize> = BTreeMap::new();

    // calls that are the other organelle's DNA (organelle_origin), from the edited calls and the
    // reconstructions (pd.concat of their columns: an edited copy is known by its location)
    let (ec, tg) = (&loaded[0], &loaded[2]);
    let located = ["contig", "corrected_start", "corrected_end"].iter().all(|c| ec.idx(c).is_some() || tg.idx(c).is_some());
    let mut calls = Vec::new();
    for t in [ec, tg] {
        for r in 0..t.len() {
            let Some(protein) = t.get(r, "protein") else { continue };
            let at = match (located, int(t, r, "corrected_start")) {
                (true, Some(s)) => Some((t.get(r, "contig").unwrap_or("nan"), s, int(t, r, "corrected_end").unwrap_or(0))),
                _ => None,
            };
            calls.push(foreign::Call { species: text(t, r, "species"), organelle: text(t, r, "organelle"), gene: text(t, r, "gene"), protein, at });
        }
    }
    let pipe = data::pipeline_dir()?;
    let foreign = foreign::foreign_calls(&pipe, &calls);
    for ((_, organelle, _), origin) in &foreign {
        *stats.entry(format!("{organelle}_calls_{}_derived", if *origin == "pltd" { "plastid" } else { "mito" })).or_default() += 1;
    }

    let (mut n_written, mut n_unitig, mut n_no_fasta, mut n_noted) = (0, 0, 0, 0);
    let mut written: HashSet<PathBuf> = HashSet::new();
    let notes = unitig::load_linearisation_notes(&analysis.join("qc_basic_stats/results/low_depth_paths.tsv"))?;
    let map_dir = analysis.join("unitig_coords/results/unitig_map");
    for organelle in ORGANELLES.iter().filter(|o| organelles.iter().any(|x| x == *o)) {
        let mut species_here: Vec<&str> = all_hits.iter().filter(|(_, o, _)| o == organelle).map(|(s, _, _)| s.as_str()).collect();
        species_here.sort();
        species_here.dedup();
        for sp in species_here {
            let fasta = species::resolve_species(&root.join("data").join(species::data_dir(organelle)).join(sp), organelle)?.map(|a| a.ctg_fasta);
            let records = fasta.as_deref().map(unitig::read_fasta).transpose()?;
            let ctx = records.as_deref().map(|r| unitig::load_seq_context(r, &map_dir.join(format!("{sp}.{organelle}.tsv")))).transpose()?;
            let t = Tables {
                editing_calls: subset(&loaded[0], sp, organelle),
                editing_edits: subset(&loaded[1], sp, organelle),
                ts_genes: subset(&loaded[2], sp, organelle),
                ts_exons: subset(&loaded[3], sp, organelle),
                ts_edits: subset(&loaded[4], sp, organelle),
                shifts: subset(&loaded[5], sp, organelle),
                ts_shifts: subset(&loaded[6], sp, organelle),
                ts_junctions: subset(&loaded[7], sp, organelle),
            };
            let mut seqs = HashMap::new();
            for (h, s) in records.iter().flatten() {
                seqs.insert(unitig::first_word(h).to_string(), s.to_ascii_uppercase().into_bytes());
            }
            let cx = Ctx {
                organelle,
                expected: &expected,
                circular: ctx.as_ref().map(|c| c.names.iter().filter(|n| c.circular[*n]).map(|n| (n.clone(), c.lengths[n])).collect()).unwrap_or_default(),
                foreign: foreign.keys().filter(|(s, o, _)| s == sp && o == organelle).map(|(_, _, k)| k.clone()).collect(),
                seqs,
            };
            let hits: Vec<Hit> = all_hits.iter().filter(|(s, o, _)| s == sp && o == organelle).map(|(_, _, h)| h.clone()).collect();
            let mut lines = build_species_gff(hits, &t, &cx, &mut stats);
            let trows: Vec<usize> = (0..transfers.len()).filter(|&r| transfers.get(r, "species") == Some(sp) && transfers.get(r, "organelle") == Some(organelle)).collect();
            if !lines.is_empty() && !trows.is_empty() {
                let extra = transfer_lines(&transfers, &trows);
                *stats.entry("transfer_regions".into()).or_default() += extra.len();
                lines.extend(extra);
                sort_lines(&mut lines);
            }
            if lines.is_empty() {
                continue;
            }
            let out_path = out_dir.join(format!("{sp}.{organelle}.gff"));
            let Some(ctx) = ctx else {
                n_no_fasta += 1;
                fs::write(&out_path, format!("##gff-version 3\n{}\n", lines.join("\n")))?;
                written.insert(out_path);
                n_written += 1;
                continue;
            };
            let (ctg_lines, unitig_lines) = unitig::add_unitig_layer(&lines, &ctx);
            let low_frac = if *organelle == "mito" { notes.get(sp).copied() } else { None };
            n_noted += low_frac.is_some() as usize;
            let (pragmas, regions) = unitig::ctg_header(&ctx, &ctx.names, low_frac);
            fs::write(&out_path, unitig::assemble(&pragmas, &regions, &ctg_lines)).with_context(|| format!("writing {}", out_path.display()))?;
            written.insert(out_path);
            n_written += 1;
            if !unitig_lines.is_empty() {
                let unitigs = unitig::unitigs_of(&unitig_lines);
                let path = unitig_dir.join(format!("{sp}.{organelle}.unitig.gff"));
                let (pragmas, regions) = unitig::unitig_header(&ctx, &unitigs, low_frac);
                fs::write(&path, unitig::assemble(&pragmas, &regions, &unitig_lines)).with_context(|| format!("writing {}", path.display()))?;
                written.insert(path);
                n_unitig += 1;
            }
        }
    }
    // a full run defines the result set: a GFF from an earlier run for an assembly no longer
    // annotated describes contigs that may not exist any more
    let mut n_stale = 0;
    for (dir, suffix) in [(&out_dir, ".gff"), (&unitig_dir, ".unitig.gff")] {
        for e in fs::read_dir(dir)? {
            let p = e?.path();
            if p.is_file() && p.file_name().is_some_and(|n| n.to_string_lossy().ends_with(suffix)) && !written.contains(&p) {
                fs::remove_file(&p)?;
                n_stale += 1;
            }
        }
    }
    eprintln!("[info] build_gff: removed {n_stale} stale GFFs from earlier runs");
    eprintln!(
        "[info] build_gff: {n_written} species -> {} ({n_unitig} with unitig-level GFF -> {}; {n_no_fasta} without a resolvable ctg.fasta, no region/unitig layer; {n_noted} marked linearisation=uncertain)",
        out_dir.display(),
        unitig_dir.display()
    );
    eprintln!("[info] build_gff: {}", stats.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(" "));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_as_python_formats_them() {
        // build/pkgenv's Python: f"{x:.2e}", f"{x:.1f}"
        assert_eq!(sci(1.234e-45, 2), "1.23e-45");
        assert_eq!(sci(3.0e-5, 2), "3.00e-05");
        assert_eq!(sci(0.0, 2), "0.00e+00");
        assert_eq!(sci(12345.0, 2), "1.23e+04");
        assert_eq!(fixed(f64::NAN, 1), "nan");
        assert_eq!(fixed(2.25, 1), "2.2");
    }

    #[test]
    fn attributes_leave_out_empty_values() {
        let a = [("ID", Some("x".to_string())), ("b", None), ("c", Some(String::new())), ("n", Some("0".into()))];
        assert_eq!(attrs(&a), "ID=x;n=0");
    }

    #[test]
    fn origin_gap_the_last_of_equal_widest() {
        let p = |n, s, e| Part { contig: "c".into(), start: s, end: e, strand: "+".into(), score: 0.0, exon_number: n, phase: None };
        // exons at 10-20 and 980-990 of a 1,000 bp contig: the gap round the origin (30) is the
        // narrower, so exon 2 (10-20) moves on by the length
        let mut parts = vec![p(1, 980, 990), p(2, 10, 20)];
        let moved = across_origin(&mut parts, 1000);
        assert_eq!(moved, HashSet::from([2]));
        assert_eq!((parts[1].start, parts[1].end), (1010, 1020));
        let mut near = vec![p(1, 100, 200), p(2, 300, 400)];
        assert!(across_origin(&mut near, 1000).is_empty());
    }
}
