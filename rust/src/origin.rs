//! Genes across the origin of a circular contig (common/origin.py).
//!
//! A circular genome given as linear sequence starts at an arbitrary base, and a gene through
//! that base is called as two partial genes, one at each end. `poa run` finds such genes after
//! gene calling (the same gene within EDGE bp of a contig's start and of its end, same strand, on
//! a contig not marked circular=false), moves that contig's origin to the middle of its longest
//! gene-free stretch ([`rotate_fasta`]), annotates again, and at the end maps every coordinate of
//! the GFFs and output tables back onto the input ([`unrotate_gff`], [`unrotate_table`]).
//!
//! Back on the input, a feature across the origin keeps start <= end with its end past the
//! contig's length (GFF3's convention for circular sequences; the region gets Is_circular=true),
//! and its child features are placed the same way. A trans-spliced gene's features keep their own
//! places, and its gene and mRNA rows span them on each contig. Offsets are 0-based:
//! rotated[i] = original[(i + offset) % length].

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::sync::LazyLock;

use anyhow::{Context, Result};
use regex::Regex;

use crate::frame::{Frame, Kind};
use crate::pyfmt::py_lines;

const EDGE: i64 = 10;
static CIRCULAR_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"\bcircular=(true|false)\b").unwrap());
static ATTR_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?:^|;)(ID|Parent)=([^;]+)").unwrap());
static OTHER_REGION_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(other_region=)([^;:]+):(\d+)-(\d+)").unwrap());

/// Per output table: (contig column, interval columns (start, end), point columns).
pub const TABLE_COORDS: [(&str, &str, &[(&str, &str)], &[&str]); 7] = [
    ("gene_calls.tsv", "contig_id", &[("start", "end")], &[]),
    ("edited_gene_calls.tsv", "contig", &[("hit_start", "hit_end"), ("raw_start", "raw_end"), ("corrected_start", "corrected_end")], &[]),
    ("predicted_edits.tsv", "contig", &[("hit_start", "hit_end")], &["genomic_pos"]),
    ("frameshifts.tsv", "contig", &[("hit_start", "hit_end"), ("start", "end"), ("window_start", "window_end")], &[]),
    ("reconstructed_exons.tsv", "contig", &[("start", "end")], &[]),
    ("reconstructed_frameshifts.tsv", "contig", &[("start", "end"), ("window_start", "window_end")], &[]),
    // its other_* columns point into the other organelle (unrotate_table)
    ("organelle_transfers.tsv", "contig", &[("start", "end")], &[]),
];

/// Python's `%` (the sign of the divisor).
fn py_mod(a: i64, n: i64) -> i64 {
    a.rem_euclid(n)
}

/// read_fasta: (header line without '>', sequence) per record, sequence lines stripped.
pub fn read_fasta(path: &Path) -> Result<Vec<(String, String)>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut out: Vec<(String, String)> = Vec::new();
    for line in py_lines(&text) {
        if let Some(h) = line.strip_prefix('>') {
            out.push((h.to_string(), String::new()));
        } else if let Some(r) = out.last_mut() {
            r.1.push_str(line.trim());
        }
    }
    Ok(out)
}

/// A contig's length (in characters) and whether an oatk-style header says it is circular.
pub type Contigs = HashMap<String, (i64, Option<bool>)>;

/// contigs: contig (first word of its header) -> (length, circular= of its header if any).
pub fn contigs(path: &Path) -> Result<Contigs> {
    Ok(read_fasta(path)?
        .into_iter()
        .map(|(h, s)| {
            let circ = CIRCULAR_RE.captures(&h).map(|c| &c[1] == "true");
            (h.split_whitespace().next().unwrap_or("").to_string(), (s.chars().count() as i64, circ))
        })
        .collect())
}

/// One gene call of gene_calls.tsv as origin.py reads it.
#[derive(Clone, Debug)]
pub struct Call {
    pub contig: String,
    pub gene: String,
    pub strand: String,
    pub start: i64,
    pub end: i64,
}

/// The calls of `organelle` and `species` in gene_calls.tsv (`calls[(calls.organelle == o) &
/// (calls.species == name)]`). A column pandas reads as numbers matches no name, so a table whose
/// contig_id, species or organelle column is all numbers gives no calls to move an origin by.
pub fn read_calls(path: &Path, organelle: &str, species: &str) -> Result<Vec<Call>> {
    let f = Frame::read_tsv(path)?;
    let kinds = f.kinds();
    let text = |c: &str| f.idx(c).is_some_and(|i| kinds[i] == Kind::Object);
    if f.is_empty() || !(text("contig_id") && text("species") && text("organelle")) {
        return Ok(Vec::new());
    }
    let num = |r: usize, c: &str| -> Result<i64> {
        let i = f.idx(c).with_context(|| format!("{}: no column {c}", path.display()))?;
        f.get(r, c).and_then(|t| kinds[i].as_int(t)).with_context(|| format!("{}: row {} has no {c}", path.display(), r + 2))
    };
    let mut out = Vec::new();
    for r in 0..f.len() {
        if f.get(r, "organelle") != Some(organelle) || f.get(r, "species") != Some(species) {
            continue;
        }
        out.push(Call {
            contig: f.get(r, "contig_id").unwrap_or("").to_string(),
            gene: f.get(r, "gene").unwrap_or("").to_string(),
            strand: f.get(r, "strand").unwrap_or("").to_string(),
            start: num(r, "start")?,
            end: num(r, "end")?,
        });
    }
    Ok(out)
}

/// split_genes: contig -> the genes called at both ends of it, by contig.
pub fn split_genes(calls: &[Call], lengths: &Contigs) -> BTreeMap<String, Vec<String>> {
    let mut by: BTreeMap<&str, Vec<&Call>> = BTreeMap::new();
    for c in calls {
        by.entry(c.contig.as_str()).or_default().push(c);
    }
    let mut out = BTreeMap::new();
    for (contig, g) in by {
        let Some(&(length, circular)) = lengths.get(contig) else { continue };
        if circular == Some(false) {
            continue;
        }
        let head: HashSet<(&str, &str)> = g.iter().filter(|c| c.start <= EDGE).map(|c| (c.gene.as_str(), c.strand.as_str())).collect();
        let tail: HashSet<(&str, &str)> = g.iter().filter(|c| c.end >= length - EDGE).map(|c| (c.gene.as_str(), c.strand.as_str())).collect();
        let mut genes: Vec<String> = head.intersection(&tail).map(|(g, _)| g.to_string()).collect();
        genes.sort();
        genes.dedup();
        if !genes.is_empty() {
            out.insert(contig.to_string(), genes);
        }
    }
    out
}

/// new_origin: the middle of the longest stretch no call covers, going round the circle (the
/// calls of one contig).
pub fn new_origin(calls: &[&Call], length: i64) -> i64 {
    let mut ivs: Vec<(i64, i64)> = calls.iter().map(|c| (c.start, c.end)).collect();
    ivs.sort();
    let Some(&first) = ivs.first() else { return 0 };
    let mut merged = vec![first];
    for &(s, e) in &ivs[1..] {
        let last = merged.last_mut().unwrap();
        if s <= last.1 {
            last.1 = last.1.max(e);
        } else {
            merged.push((s, e));
        }
    }
    let (mut best_len, mut best_mid) = (-1i64, 0i64);
    for (k, &(_, e)) in merged.iter().enumerate() {
        let nxt = if k + 1 < merged.len() { merged[k + 1].0 } else { merged[0].0 + length };
        if nxt - e > best_len {
            best_len = nxt - e;
            best_mid = py_mod(e + (nxt - e).div_euclid(2), length);
        }
    }
    best_mid
}

/// rotate_fasta: `path` rewritten with each contig in `offsets` starting at its offset (every
/// record rewrapped at 80 characters).
pub fn rotate_fasta(path: &Path, offsets: &BTreeMap<String, i64>) -> Result<()> {
    let mut out = String::new();
    for (h, seq) in read_fasta(path)? {
        let name = h.split_whitespace().next().unwrap_or("");
        let chars: Vec<char> = seq.chars().collect();
        let k = offsets.get(name).copied().unwrap_or(0).clamp(0, chars.len() as i64) as usize;
        let rotated: Vec<char> = chars[k..].iter().chain(&chars[..k]).copied().collect();
        out.push('>');
        out.push_str(&h);
        out.push('\n');
        for piece in rotated.chunks(80) {
            out.extend(piece);
            out.push('\n');
        }
    }
    fs::write(path, out).with_context(|| format!("writing {}", path.display()))
}

pub fn point(p: i64, offset: i64, length: i64) -> i64 {
    py_mod(p + offset, length)
}

/// interval: 0-based half-open [s, e) on the rotated contig -> on the input; the end may pass
/// the length (the interval crosses the origin).
pub fn interval(s: i64, e: i64, offset: i64, length: i64) -> (i64, i64) {
    let s2 = py_mod(s + offset, length);
    (s2, s2 + (e - s))
}

/// dict(ATTR_RE.findall(attrs)): ID and Parent (the last of each).
fn attrs(a: &str) -> HashMap<&str, &str> {
    ATTR_RE.captures_iter(a).map(|c| (c.get(1).unwrap().as_str(), c.get(2).unwrap().as_str())).collect()
}

fn parse(t: &str) -> Result<i64> {
    t.trim().parse().with_context(|| format!("not an integer: {t:?}"))
}

/// unrotate_gff: a GFF3 written on rotated contigs mapped back onto the input contigs (comment
/// and short lines first, as they came, then the features sorted by contig, start, regions
/// first).
pub fn unrotate_gff(path: &Path, offsets: &BTreeMap<String, i64>, lengths: &HashMap<String, i64>) -> Result<()> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let lines = py_lines(&text);
    let is_feature = |l: &str, f: &[&str]| !l.starts_with('#') && f.len() >= 9;
    let mut parent: HashMap<String, String> = HashMap::new();
    for l in &lines {
        let f: Vec<&str> = l.split('\t').collect();
        if !is_feature(l, &f) {
            continue;
        }
        let a = attrs(f[8]);
        if let (Some(id), Some(p)) = (a.get("ID"), a.get("Parent")) {
            parent.entry(id.to_string()).or_insert_with(|| p.split(',').next().unwrap_or("").to_string());
        }
    }
    let root = |fid: &str| -> String {
        let mut fid = fid.to_string();
        let mut seen = HashSet::new();
        while let Some(p) = parent.get(&fid) {
            if !seen.insert(fid.clone()) {
                break;
            }
            fid = p.clone();
        }
        fid
    };
    // where each top-level feature starts on the input, per contig
    let mut root_start: HashMap<(String, String), i64> = HashMap::new();
    for l in &lines {
        let f: Vec<&str> = l.split('\t').collect();
        if !is_feature(l, &f) || !offsets.contains_key(f[0]) || f[2] == "region" {
            continue;
        }
        let a = attrs(f[8]);
        if let (None, Some(id)) = (a.get("Parent"), a.get("ID")) {
            let s = interval(parse(f[3])? - 1, parse(f[4])?, offsets[f[0]], lengths[f[0]]).0;
            let e = root_start.entry((f[0].to_string(), id.to_string())).or_insert(s);
            *e = (*e).min(s);
        }
    }
    // trans-spliced genes: their parts are not one stretch to keep together
    let trans: HashSet<Option<String>> = lines
        .iter()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f.len() >= 9 && !f[0].starts_with('#') && f[8].contains("exception=trans-splicing") && !attrs(f[8]).contains_key("Parent"))
        .map(|f| attrs(f[8]).get("ID").map(|s| s.to_string()))
        .collect();
    let in_trans = |rid: &str| trans.contains(&Some(rid.to_string()));

    let mut head: Vec<String> = Vec::new();
    let mut body: Vec<Vec<String>> = Vec::new();
    for l in &lines {
        let mut f: Vec<String> = l.split('\t').map(str::to_string).collect();
        if l.starts_with('#') || f.len() < 9 {
            head.push(l.to_string());
            continue;
        }
        if let Some(&k) = offsets.get(&f[0]) {
            if f[2] == "region" {
                if !f[8].contains("Is_circular=") {
                    f[8] += ";Is_circular=true";
                }
            } else {
                let n = lengths[&f[0]];
                let (mut s, mut e) = interval(parse(&f[3])? - 1, parse(&f[4])?, k, n);
                let a = attrs(&f[8]);
                let first = a.get("Parent").map_or("", |p| p.split(',').next().unwrap_or(""));
                let rid = root(if first.is_empty() { a.get("ID").copied().unwrap_or("") } else { first });
                if let Some(&rs) = root_start.get(&(f[0].clone(), rid.clone()))
                    && !in_trans(&rid)
                    && s < rs
                {
                    // past the origin, inside its gene
                    (s, e) = (s + n, e + n);
                }
                f[3] = (s + 1).to_string();
                f[4] = e.to_string();
            }
        }
        body.push(f);
    }
    // a trans-spliced gene's gene and mRNA rows span its parts on each contig
    if !trans.is_empty() {
        let mut span: HashMap<(String, String), (i64, i64)> = HashMap::new();
        for f in &body {
            let a = attrs(&f[8]);
            let Some(p) = a.get("Parent") else { continue };
            if matches!(f[2].as_str(), "gene" | "mRNA" | "region") {
                continue;
            }
            let rid = root(p.split(',').next().unwrap_or(""));
            if in_trans(&rid) {
                let (s, e) = (parse(&f[3])?, parse(&f[4])?);
                let v = span.entry((f[0].clone(), rid)).or_insert((s, e));
                *v = (v.0.min(s), v.1.max(e));
            }
        }
        for f in &mut body {
            if matches!(f[2].as_str(), "gene" | "mRNA") && offsets.contains_key(&f[0]) {
                let rid = root(attrs(&f[8]).get("ID").copied().unwrap_or(""));
                if let Some(&(s, e)) = span.get(&(f[0].clone(), rid)) {
                    f[3] = s.to_string();
                    f[4] = e.to_string();
                }
            }
        }
    }
    let mut keyed: Vec<((String, i64, u8), Vec<String>)> = Vec::with_capacity(body.len());
    for f in body {
        let key = (f[0].clone(), parse(&f[3])?, u8::from(f[2] != "region"));
        keyed.push((key, f));
    }
    keyed.sort_by(|a, b| a.0.cmp(&b.0)); // stable
    let mut out: Vec<String> = head;
    out.extend(keyed.into_iter().map(|(_, f)| f.join("\t")));
    fs::write(path, out.join("\n") + "\n").with_context(|| format!("writing {}", path.display()))
}

/// The exons table as unrotate_table reads it for reconstructed_edits.tsv: (species, organelle,
/// gene, slot) -> contig, the first row of each.
pub struct ExonContigs {
    kinds: [Kind; 4],
    contig_kind: Kind,
    map: HashMap<[String; 4], Option<String>>,
}

const EXON_KEYS: [&str; 4] = ["species", "organelle", "gene", "slot"];

impl ExonContigs {
    /// From reconstructed_exons.tsv as it was before being mapped back; none if it is empty or
    /// lacks a column.
    pub fn read(path: &Path) -> Result<Option<ExonContigs>> {
        if !path.exists() {
            return Ok(None);
        }
        let f = Frame::read_tsv(path)?;
        if f.is_empty() {
            return Ok(None);
        }
        let kinds_all = f.kinds();
        let (Some(ci), Some(idx)) = (f.idx("contig"), EXON_KEYS.iter().map(|k| f.idx(k)).collect::<Option<Vec<usize>>>()) else {
            return Ok(None);
        };
        let kinds = [kinds_all[idx[0]], kinds_all[idx[1]], kinds_all[idx[2]], kinds_all[idx[3]]];
        let mut map = HashMap::new();
        for row in &f.rows {
            let key = std::array::from_fn(|j| norm(kinds[j], row[idx[j]].as_deref()));
            map.entry(key).or_insert_with(|| row[ci].clone());
        }
        Ok(Some(ExonContigs { kinds, contig_kind: kinds_all[ci], map }))
    }
}

/// A cell as a key: missing cells as NaN (equal to nothing), text as it is, numbers by value
/// (1 == 1.0 in Python, and a number never equals text).
fn norm(k: Kind, t: Option<&str>) -> String {
    match (k, t) {
        (_, None) => "\u{0}nan".into(),
        (Kind::Object, Some(t)) => format!("s{t}"),
        (Kind::Bool, Some(t)) => format!("b{}", k.write(t)),
        (k, Some(t)) => match t.trim().parse::<f64>() {
            Ok(v) if v.is_finite() && v.fract() == 0.0 && v.abs() < 9e15 => format!("n{}", v as i64),
            Ok(v) => format!("n{v:?}"),
            Err(_) => format!("n{}", k.write(t)),
        },
    }
}

/// unrotate_table: one output table's coordinates mapped back onto the input contigs, for the
/// rows of `organelle`; the table rewritten as pandas' read_csv/to_csv round trip writes it.
pub fn unrotate_table(path: &Path, organelle: &str, offsets: &BTreeMap<String, i64>, lengths: &HashMap<String, i64>, exons: Option<&ExonContigs>) -> Result<()> {
    let mut f = Frame::read_tsv(path)?;
    if f.is_empty() {
        return Ok(());
    }
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
    let mut kinds = f.kinds();
    let (ccol, intervals, points): (String, Vec<(&str, &str)>, Vec<&str>) = if name == "reconstructed_edits.tsv" {
        let Some(ex) = exons else { return Ok(()) };
        let idx: Option<Vec<usize>> = EXON_KEYS.iter().map(|k| f.idx(k)).collect();
        let idx = idx.with_context(|| format!("{}: no species/organelle/gene/slot columns", path.display()))?;
        let mine = idx.iter().map(|&i| kinds[i]).collect::<Vec<_>>();
        let contig: Vec<Option<String>> = f
            .rows
            .iter()
            .map(|row| {
                let key: [String; 4] = std::array::from_fn(|j| norm(mine[j], row[idx[j]].as_deref()));
                // numbers and text never match across the two tables' kinds
                let same = (0..4).all(|j| (mine[j] == Kind::Object) == (ex.kinds[j] == Kind::Object));
                if same { ex.map.get(&key).cloned().flatten() } else { None }
            })
            .collect();
        f.set_col("_contig", contig);
        kinds.push(ex.contig_kind);
        ("_contig".into(), vec![], vec!["genomic_pos"])
    } else if let Some(&(_, c, iv, pt)) = TABLE_COORDS.iter().find(|t| t.0 == name) {
        (c.to_string(), iv.to_vec(), pt.to_vec())
    } else {
        return Ok(());
    };
    let has = |c: &str| f.idx(c).is_some();
    let intervals: Vec<(usize, usize)> = intervals.iter().filter(|(a, b)| has(a) && has(b)).map(|(a, b)| (f.idx(a).unwrap(), f.idx(b).unwrap())).collect();
    let points: Vec<usize> = points.iter().filter_map(|p| f.idx(p)).collect();
    let (ci, oi) = (f.idx(&ccol).with_context(|| format!("{}: no column {ccol}", path.display()))?, f.idx("organelle"));
    let text_contigs = kinds[ci] == Kind::Object;
    let int = |k: Kind, cell: &Option<String>| -> Result<Option<i64>> {
        match cell {
            None => Ok(None),
            Some(t) => k.as_int(t).map(Some).with_context(|| format!("{}: not an integer: {t:?}", path.display())),
        }
    };
    for r in 0..f.len() {
        let row_org = oi.and_then(|i| f.rows[r][i].as_deref());
        let Some(c) = f.rows[r][ci].clone().filter(|_| text_contigs) else { continue };
        if row_org != Some(organelle) || !offsets.contains_key(&c) {
            continue;
        }
        let (k, n) = (offsets[&c], lengths[&c]);
        for &(si, ei) in &intervals {
            if let Some(s) = int(kinds[si], &f.rows[r][si])? {
                let e = int(kinds[ei], &f.rows[r][ei])?.with_context(|| format!("{}: a start without an end", path.display()))?;
                let (s2, e2) = interval(s, e, k, n);
                f.rows[r][si] = Some(kinds[si].int_cell(s2));
                f.rows[r][ei] = Some(kinds[ei].int_cell(e2));
            }
        }
        for &pi in &points {
            if let Some(p) = int(kinds[pi], &f.rows[r][pi])? {
                f.rows[r][pi] = Some(kinds[pi].int_cell(point(p, k, n)));
            }
        }
    }
    if name == "organelle_transfers.tsv" && f.idx("other_organelle").is_some() {
        // where a shared stretch lies in the other organelle, when that is `organelle`
        let (oo, oc) = (f.idx("other_organelle").unwrap(), f.idx("other_contig"));
        let (os, oe) = (f.idx("other_start"), f.idx("other_end"));
        if let (Some(oc), Some(os), Some(oe)) = (oc, os, oe) {
            let text = kinds[oc] == Kind::Object;
            for r in 0..f.len() {
                let Some(c) = f.rows[r][oc].clone().filter(|_| text) else { continue };
                if f.rows[r][oo].as_deref() != Some(organelle) || !offsets.contains_key(&c) || f.rows[r][os].is_none() {
                    continue;
                }
                let s = int(kinds[os], &f.rows[r][os])?.unwrap();
                let e = int(kinds[oe], &f.rows[r][oe])?.with_context(|| format!("{}: other_start without other_end", path.display()))?;
                let (s2, e2) = interval(s, e, offsets[&c], lengths[&c]);
                f.rows[r][os] = Some(kinds[os].int_cell(s2));
                f.rows[r][oe] = Some(kinds[oe].int_cell(e2));
            }
        }
        // astype("Int64"): whole numbers, missing ones empty
        for col in ["other_start", "other_end", "aligned_bp"] {
            if let Some(i) = f.idx(col) {
                let k = kinds[i];
                for row in &mut f.rows {
                    if let Some(t) = &row[i] {
                        let v = k.as_int(t).with_context(|| format!("{}: {col} {t:?} is not a whole number", path.display()))?;
                        row[i] = Some(v.to_string());
                    }
                }
                kinds[i] = Kind::Int;
            }
        }
    }
    if let Some(i) = f.idx("_contig") {
        f.cols.remove(i);
        kinds.remove(i);
        for row in &mut f.rows {
            row.remove(i);
        }
    }
    fs::write(path, f.to_csv_typed(&kinds)).with_context(|| format!("writing {}", path.display()))
}

/// unrotate_other_regions: `other_region=contig:start-end` attributes (--cross-align) of a GFF3
/// that point into contigs of the OTHER organelle, whose origins `offsets` moved, mapped back.
pub fn unrotate_other_regions(path: &Path, offsets: &BTreeMap<String, i64>, lengths: &HashMap<String, i64>) -> Result<()> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut bad = None;
    let out = OTHER_REGION_RE.replace_all(&text, |c: &regex::Captures| {
        let name = &c[2];
        let Some(&k) = offsets.get(name) else { return c[0].to_string() };
        match (c[3].parse::<i64>(), c[4].parse::<i64>()) {
            (Ok(s), Ok(e)) => {
                let (s2, e2) = interval(s - 1, e, k, lengths[name]);
                format!("{}{name}:{}-{e2}", &c[1], s2 + 1)
            }
            _ => {
                bad = Some(c[0].to_string());
                c[0].to_string()
            }
        }
    });
    if let Some(b) = bad {
        anyhow::bail!("{}: coordinates out of range in {b}", path.display());
    }
    fs::write(path, out.as_bytes()).with_context(|| format!("writing {}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(contig: &str, gene: &str, start: i64, end: i64) -> Call {
        Call { contig: contig.into(), gene: gene.into(), strand: "+".into(), start, end }
    }

    #[test]
    fn origin_moves_as_the_python() {
        // origin.py in build/pkgenv: split_genes and new_origin on these calls
        let calls = [call("c", "rpl2", 0, 500), call("c", "rpl2", 9500, 10000), call("c", "psbA", 2000, 3000), call("d", "x", 0, 5)];
        let lengths: Contigs = [("c".to_string(), (10000, Some(true))), ("d".to_string(), (100, Some(false)))].into_iter().collect();
        let split = split_genes(&calls, &lengths);
        assert_eq!(split.into_iter().collect::<Vec<_>>(), vec![("c".to_string(), vec!["rpl2".to_string()])]);
        let on_c: Vec<&Call> = calls.iter().filter(|c| c.contig == "c").collect();
        assert_eq!(new_origin(&on_c, 10000), 6250);
        assert_eq!(interval(9000, 9500, 6250, 10000), (5250, 5750));
        assert_eq!(interval(3700, 4000, 6250, 10000), (9950, 10250));
        assert_eq!(point(3750, 6250, 10000), 0);
    }
}
