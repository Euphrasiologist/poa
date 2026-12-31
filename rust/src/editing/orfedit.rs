//! orfedit scan-batch, in process (scan.run_orfedit): the orfedit library run on manifest rows
//! held in memory, its three tables written as scan-batch writes them and read back as scan.py
//! reads them (all text, the cells pandas reads as missing missing), the copies split out of the
//! gene labels, and the weak copies dropped.
//!
//! scan-batch's groups (rows of one FASTA) come out in manifest order, as orfedit writes them
//! from 8420132 on (0.2.2 wrote them in HashMap order); the rows are aligned in parallel, not
//! just the groups.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Result, bail};
use orfedit::fasta::FastaIndex;
use orfedit::profile::Profile;
use orfedit::{ScanOutcome, ScanParams, scan_gene};
use rayon::prelude::*;

use super::manifest::{self, COPY_SEP, Row};
use crate::frame::Frame;

/// No stop read through in a plastid profile's last this many columns, for a lineage that reads
/// stops through (PLASTID_STOP_EDIT_END_MARGIN).
pub const PLASTID_STOP_EDIT_END_MARGIN: usize = 30;
const STOP_SEARCH: usize = 50;
const START_SEARCH: usize = 10;
const INTERNAL_STOP_PENALTY: f64 = 20.0;
const END_MARGIN: usize = 25;
/// An extra copy keeps its correction only if orfedit aligns at least this much of the profile.
const MIN_COPY_COVERAGE: f64 = 0.8;

const CALL_COLUMNS: [&str; 17] = [
    "species",
    "organelle",
    "gene",
    "frame",
    "score",
    "raw_start",
    "raw_end",
    "corrected_start",
    "corrected_end",
    "changed",
    "n_edits",
    "n_columns_aligned",
    "n_columns_total",
    "includes_stop",
    "n_frameshifts",
    "protein",
    "n_internal_stops",
];
const EDIT_COLUMNS: [&str; 7] = ["species", "organelle", "gene", "genomic_pos", "profile_column", "resulting_aa", "edit"];
const SHIFT_COLUMNS: [&str; 10] =
    ["species", "organelle", "gene", "start", "end", "n_bases", "profile_column", "window_start", "window_end", "near_end"];

/// The options scan.run_orfedit passes; None is an option left out.
#[derive(Clone, Debug)]
pub struct Opts {
    pub flank: i64,
    pub edit_penalty: f64,
    pub frameshift_penalty: f64,
    pub stop_edit_penalty: Option<f64>,
    pub reverse_edit_penalty: Option<f64>,
    pub known_edit_penalty: Option<f64>,
    pub novel_edit_penalty: Option<f64>,
    pub upstream_start: Vec<String>,
    pub edited_stop: Vec<String>,
}

/// (gene calls, edits, frameshifts)
pub type Tables = [Frame; 3];

/// Runs scan-batches, keeping the FASTAs and profiles loaded from one to the next.
pub struct Orfedit {
    work_dir: PathBuf,
    fastas: HashMap<String, Option<Arc<FastaIndex>>>,
    profiles: HashMap<String, Option<Arc<Profile>>>,
}

impl Orfedit {
    pub fn new(work_dir: PathBuf) -> Orfedit {
        Orfedit { work_dir, fastas: HashMap::new(), profiles: HashMap::new() }
    }

    /// scan.run_orfedit: one scan-batch over `rows` (`tag` names its manifest).
    pub fn run(&mut self, rows: &[Row], tag: &str, o: &Opts) -> Result<Tables> {
        let mut stop_margin = 0;
        if o.stop_edit_penalty.is_some() && rows.iter().any(|r| r.organelle == "pltd") {
            stop_margin = PLASTID_STOP_EDIT_END_MARGIN;
            if rows.iter().any(|r| r.organelle != "pltd") {
                // the margin is for plastid genes only: one run for each organelle
                let (pltd, mito): (Vec<Row>, Vec<Row>) = rows.iter().cloned().partition(|r| r.organelle == "pltd");
                let a = self.run(&mito, &format!("{tag}.mito"), o)?;
                let b = self.run(&pltd, &format!("{tag}.pltd"), o)?;
                return Ok(std::array::from_fn(|i| Frame::concat(&[&a[i], &b[i]])));
            }
        }
        if let Some(r) = rows.iter().find(|r| r.strand.is_empty()) {
            // orfedit reads the whole manifest first, and stops at a row without a strand
            bail!("orfedit scan-batch failed: empty strand for {} {} {}", r.species, r.organelle, r.gene);
        }
        let path = self.work_dir.join(format!("manifest.{tag}.tsv"));
        manifest::write_manifest(rows, &path)?;
        let margin_note = if stop_margin > 0 {
            format!(" (no stop read through in a profile's last {stop_margin} columns)")
        } else {
            String::new()
        };
        eprintln!("[info] scan_editing: {tag} manifest has {} rows -> {}{margin_note}", rows.len(), path.display());
        let params = ScanParams {
            gap_open: 8.0,
            gap_extend: 1.0,
            edit_penalty: o.edit_penalty,
            reverse_edit_penalty: o.reverse_edit_penalty.unwrap_or(f64::INFINITY),
            stop_edit_penalty: o.stop_edit_penalty.unwrap_or(f64::INFINITY),
            stop_edit_end_margin: stop_margin,
            known_edit_penalty: o.known_edit_penalty,
            novel_edit_penalty: o.novel_edit_penalty,
            flank: o.flank,
            frameshift_penalty: o.frameshift_penalty,
            frameshift_flank: orfedit::FRAMESHIFT_FLANK,
            frameshift_max_deleted: orfedit::FRAMESHIFT_MAX_DELETED,
            frameshift_min_flank_score: orfedit::FRAMESHIFT_MIN_FLANK_SCORE,
            frameshift_min_gain: orfedit::FRAMESHIFT_MIN_GAIN,
            stop_search: STOP_SEARCH,
            start_search: START_SEARCH,
            internal_stop_penalty: INTERNAL_STOP_PENALTY,
            end_margin: END_MARGIN,
            upstream_start: false,
            edited_stop: false,
        };
        let [calls, edits, shifts] = self.scan_batch(rows, &params, o);
        Ok(drop_weak_copies(split_copy_labels(calls)?, split_copy_labels(edits)?, split_copy_labels(shifts)?))
    }

    /// orfedit scan-batch's main and write_outputs, on rows in memory.
    fn scan_batch(&mut self, rows: &[Row], params: &ScanParams, o: &Opts) -> Tables {
        eprintln!("[info] orfedit: {} manifest rows", rows.len());
        let mut paths: Vec<&str> = rows.iter().map(|r| r.profile.as_str()).collect();
        paths.sort_unstable();
        paths.dedup();
        for p in paths {
            if !self.profiles.contains_key(p) {
                let loaded = match Profile::load(Path::new(p), "") {
                    Ok(x) => Some(Arc::new(x)),
                    Err(e) => {
                        eprintln!("[warn] orfedit: failed to load profile {p}: {e:#}");
                        None
                    }
                };
                self.profiles.insert(p.to_string(), loaded);
            }
        }
        // the rows by FASTA, the groups in the order their FASTA first appears
        let mut groups: Vec<(&str, Vec<&Row>)> = Vec::new();
        let mut group_of: HashMap<&str, usize> = HashMap::new();
        for r in rows {
            let i = *group_of.entry(&r.fasta).or_insert_with(|| {
                groups.push((&r.fasta, Vec::new()));
                groups.len() - 1
            });
            groups[i].1.push(r);
        }
        let mut work: Vec<(&Row, Arc<FastaIndex>, Arc<Profile>)> = Vec::new();
        for (fasta, group) in &groups {
            let idx = self.fastas.entry(fasta.to_string()).or_insert_with(|| match FastaIndex::load(Path::new(fasta)) {
                Ok(x) => Some(Arc::new(x)),
                Err(e) => {
                    eprintln!("[warn] orfedit: failed to load fasta {fasta}: {e:#}");
                    None
                }
            });
            let Some(idx) = idx.clone() else { continue };
            for r in group {
                if let Some(Some(p)) = self.profiles.get(&r.profile) {
                    work.push((r, idx.clone(), p.clone()));
                }
            }
        }
        let listed = |genes: &[String]| -> Vec<String> { genes.iter().map(|g| g.to_lowercase()).collect() };
        let (upstream, edited_stop) = (listed(&o.upstream_start), listed(&o.edited_stop));
        let in_list = |genes: &[String], r: &Row| {
            let name = r.gene.split(COPY_SEP).next().unwrap_or("").to_lowercase();
            let stem = Path::new(&r.profile).file_stem().map(|s| s.to_string_lossy().to_lowercase()).unwrap_or_default();
            genes.iter().any(|g| *g == name || *g == stem)
        };
        let results: Vec<Option<(&Row, ScanOutcome)>> = work
            .par_iter()
            .map(|(r, idx, profile)| {
                let p = ScanParams { upstream_start: in_list(&upstream, r), edited_stop: in_list(&edited_stop, r), ..*params };
                match scan_gene(idx, &r.contig, r.start, r.end, r.strand.chars().next().expect("checked in run"), profile, &p) {
                    Ok(out) => Some((*r, out)),
                    Err(e) => {
                        eprintln!("[warn] orfedit: {} {} {}: {e:#}", r.species, r.organelle, r.gene);
                        None
                    }
                }
            })
            .collect();
        let (mut calls, mut edits, mut shifts) = (Frame::new(&CALL_COLUMNS), Frame::new(&EDIT_COLUMNS), Frame::new(&SHIFT_COLUMNS));
        let (mut n, mut n_changed, mut n_shifted) = (0, 0, 0);
        for (r, out) in results.into_iter().flatten() {
            let changed = !out.edits.is_empty();
            let n_fs = out.frameshifts.iter().filter(|f| !f.near_end).count();
            (n, n_changed, n_shifted) = (n + 1, n_changed + usize::from(changed), n_shifted + usize::from(n_fs > 0));
            let id = || [r.species.clone(), r.organelle.clone(), r.gene.clone()];
            calls.push_text(
                id().into_iter()
                    .chain([
                        out.frame.to_string(),
                        format!("{:.3}", out.score),
                        r.start.to_string(),
                        r.end.to_string(),
                        out.corrected_start.to_string(),
                        out.corrected_end.to_string(),
                        changed.to_string(),
                        out.edits.len().to_string(),
                        out.n_columns_aligned.to_string(),
                        out.n_columns_total.to_string(),
                        out.includes_stop.to_string(),
                        n_fs.to_string(),
                        out.protein.clone(),
                        out.n_internal_stops.to_string(),
                    ])
                    .collect(),
            );
            for e in &out.edits {
                let kind = if e.reverse { "U>C" } else { "C>U" };
                let v = [e.genomic_pos.to_string(), e.profile_column.to_string(), e.resulting_aa.to_string(), kind.to_string()];
                edits.push_text(id().into_iter().chain(v).collect());
            }
            for f in &out.frameshifts {
                let v = [f.start, f.end, f.n_bases, f.profile_column, f.window_start, f.window_end].map(|x| x.to_string());
                shifts.push_text(id().into_iter().chain(v).chain([f.near_end.to_string()]).collect());
            }
        }
        eprintln!("[info] orfedit: {n} genes scanned, {n_changed} corrected, {n_shifted} with frameshifts");
        [calls, edits, shifts]
    }
}

/// `^([^|]+)\|(.+):(\d+)-(\d+)$` -> gene, contig, hit_start, hit_end
fn parse_label(s: &str) -> Option<[String; 4]> {
    let (gene, rest) = s.split_once(COPY_SEP)?;
    let (contig, span) = rest.rsplit_once(':')?;
    let (a, b) = span.split_once('-')?;
    let digits = |x: &str| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit());
    (!gene.is_empty() && !contig.is_empty() && digits(a) && digits(b))
        .then(|| [gene.to_string(), contig.to_string(), a.to_string(), b.to_string()])
}

/// scan.split_copy_labels: orfedit's copy-labelled genes as gene, contig, hit_start, hit_end
/// after organelle; a table with no rows only gets the three columns added at its end.
fn split_copy_labels(df: Frame) -> Result<Frame> {
    if df.is_empty() {
        let mut df = df;
        for c in ["contig", "hit_start", "hit_end"] {
            df.set_col(c, Vec::new());
        }
        return Ok(df);
    }
    let gi = df.idx("gene").expect("orfedit tables have a gene column");
    let parts: Vec<Option<[String; 4]>> = df.rows.iter().map(|r| r[gi].as_deref().and_then(parse_label)).collect();
    if parts.iter().any(Option::is_none) {
        let bad: Vec<&str> = df.rows.iter().zip(&parts).filter(|(_, p)| p.is_none()).map(|(r, _)| r[gi].as_deref().unwrap_or("nan")).take(5).collect();
        bail!("orfedit returned gene labels without a copy: {bad:?}");
    }
    let mut cols: Vec<String> = df.cols.iter().filter(|c| *c != "gene").cloned().collect();
    let at = cols.iter().position(|c| c == "organelle").expect("an organelle column") + 1;
    for (j, c) in ["gene", "contig", "hit_start", "hit_end"].iter().enumerate() {
        cols.insert(at + j, c.to_string());
    }
    let rows = df
        .rows
        .into_iter()
        .zip(parts)
        .map(|(mut r, p)| {
            r.remove(gi);
            for (j, v) in p.unwrap().into_iter().enumerate() {
                r.insert(at + j, crate::tsv::cell(v));
            }
            r
        })
        .collect();
    Ok(Frame { cols, rows })
}

type Key6 = [Option<String>; 6];

fn key6(t: &Frame, r: usize) -> Key6 {
    ["species", "organelle", "gene", "contig", "hit_start", "hit_end"].map(|c| t.get(r, c).map(String::from))
}

/// scan.drop_weak_copies: each species x gene's best-scoring copies, and any other that orfedit
/// aligned to at least MIN_COPY_COVERAGE of the profile; the edits and frameshifts of those.
fn drop_weak_copies(calls: Frame, edits: Frame, shifts: Frame) -> Tables {
    if calls.is_empty() {
        return [calls, edits, shifts];
    }
    let num = |r: usize, c: &str| calls.get(r, c).map_or(f64::NAN, |s| s.parse().unwrap_or(f64::NAN));
    let key3 = |r: usize| match (calls.get(r, "species"), calls.get(r, "organelle"), calls.get(r, "gene")) {
        (Some(a), Some(b), Some(c)) => Some((a, b, c)),
        _ => None, // a missing key is in no group
    };
    let mut max: HashMap<(&str, &str, &str), f64> = HashMap::new();
    for r in 0..calls.len() {
        let s = num(r, "score");
        if let Some(k) = key3(r)
            && !s.is_nan()
        {
            let m = max.entry(k).or_insert(f64::NAN);
            if m.is_nan() || s > *m {
                *m = s;
            }
        }
    }
    let keep: Vec<bool> = (0..calls.len())
        .map(|r| {
            let s = num(r, "score");
            let best = key3(r).and_then(|k| max.get(&k)).is_some_and(|m| *m == s);
            best || num(r, "n_columns_aligned") / num(r, "n_columns_total") >= MIN_COPY_COVERAGE
        })
        .collect();
    let kept = calls.filter(|r| keep[r]);
    let keys: HashSet<Key6> = (0..kept.len()).map(|r| key6(&kept, r)).collect();
    let of_kept = |t: Frame| if t.is_empty() { t } else { t.filter(|r| keys.contains(&key6(&t, r))) };
    let (edits, shifts) = (of_kept(edits), of_kept(shifts));
    [kept, edits, shifts]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn labels_as_the_regex() {
        assert_eq!(parse_label("atp6|ctg:1:100-900").unwrap(), ["atp6", "ctg:1", "100", "900"].map(String::from));
        assert_eq!(parse_label("a|b|c:1-2").unwrap(), ["a", "b|c", "1", "2"].map(String::from));
        assert!(parse_label("atp6").is_none());
        assert!(parse_label("|c:1-2").is_none());
        assert!(parse_label("a|c:1-x").is_none());
    }
}
