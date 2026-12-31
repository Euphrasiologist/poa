//! DNA one organelle has taken from the other (denovo_annotation/transfers.py): plastid DNA in a
//! mitogenome and, rarely, mitochondrial DNA in a plastome. Two searches, each off unless asked
//! for (poa run --cross-search, --cross-align):
//!
//! - cross_search: each organelle's contigs searched with the OTHER organelle's oatkDB models
//!   (nhmmscan on mmhm, E-value below 1e-5); a hit is kept when no model of the contigs' own
//!   organelle (from the gene-calling scan's tblout) scores within MIN_MARGIN bits of it on the
//!   same stretch, and of several on one stretch the best is kept.
//! - cross_align (both organelles): the plastid contigs aligned to the mito contigs as `blastn
//!   -task dc-megablast -evalue 1e-10 -max_target_seqs 50` aligns them, through mmat's library
//!   (no BLAST+); every alignment of at least MIN_SHARED_BP at MIN_IDENTITY or more is reported in
//!   both organelles, with where it lies in the other.
//!
//! Output: analysis/denovo_annotation/results/organelle_transfers.tsv, a row per stretch per
//! organelle it lies in (0-based half-open), sorted by species, organelle, contig, start, method.

use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use mmhm::pipeline::longtarget::LongOptions;
use mmhm::pipeline::nhmmscan::ScanDb;

use crate::denovo::{nhmmscan, work_dir};
use crate::pyfmt::{py_lines, py_round, repr};
use crate::species::{self, Counts};
use crate::tsv::csv_field;
use crate::data;

const COLUMNS: [&str; 18] = [
    "species",
    "organelle",
    "contig",
    "start",
    "end",
    "strand",
    "method",
    "name",
    "score",
    "e_value",
    "coverage",
    "identity",
    "aligned_bp",
    "own_best_score",
    "other_organelle",
    "other_contig",
    "other_start",
    "other_end",
];
/// an own-organelle model hitting this much of the shorter of the two is on the same stretch
const SAME_LOCUS_OVERLAP: f64 = 0.5;
/// bits a cross hit must beat every own-organelle model on its stretch by
const MIN_MARGIN: f64 = 10.0;
/// nhmmscan.DEFAULT_EVALUE, as float("1e-5")
const CROSS_EVALUE: f64 = 1e-5;
const BLAST_EVALUE: f64 = 1e-10;
const BLAST_MAX_TARGET_SEQS: usize = 50;
const MIN_SHARED_BP: u64 = 100;
const MIN_IDENTITY: f64 = 0.80;

fn other(organelle: &str) -> &'static str {
    if organelle == "mito" { "pltd" } else { "mito" }
}

/// One nhmmscan --tblout hit (0-based half-open on its contig).
#[derive(Clone, Debug)]
struct TblHit {
    model: String,
    contig: String,
    start: i64,
    end: i64,
    strand: String,
    e_value: f64,
    score: f64,
}

/// read_tblout: the hits of a --tblout text, those with an E-value below `max_evalue` if given.
fn read_tblout(text: &str, max_evalue: Option<f64>) -> Result<Vec<TblHit>> {
    let mut out = Vec::new();
    for line in py_lines(text) {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split_whitespace().collect();
        let field = |i: usize| f.get(i).copied().with_context(|| format!("short tblout line: {line:?}"));
        let num = |i: usize| -> Result<f64> { field(i)?.parse::<f64>().with_context(|| format!("not a number in {line:?}")) };
        let int = |i: usize| -> Result<i64> { field(i)?.parse::<i64>().with_context(|| format!("not an integer in {line:?}")) };
        let (a, b) = (int(8)?, int(9)?);
        let e = num(12)?;
        if let Some(max) = max_evalue
            && !(e < max)
        {
            continue;
        }
        let strand = field(11)?.chars().next().map(String::from).unwrap_or_default();
        out.push(TblHit { model: field(0)?.into(), contig: field(2)?.into(), start: a.min(b) - 1, end: a.max(b), strand, e_value: e, score: num(13)? });
    }
    Ok(out)
}

fn same_stretch(s1: i64, e1: i64, s2: i64, e2: i64) -> bool {
    (e1.min(e2) - s1.max(s2)) as f64 >= SAME_LOCUS_OVERLAP * (e1 - s1).min(e2 - s2) as f64
}

/// foreign_hits: the cross hits no own-organelle model scores as well on, best first, one per
/// stretch, each with the best own score there (0 if none). Hits of equal score are taken in
/// tblout order (a stable sort; pandas sorts with numpy's quicksort).
fn foreign_hits(cross: &[TblHit], own: &[TblHit]) -> Vec<(TblHit, f64)> {
    let mut own_by: HashMap<(&str, &str), Vec<&TblHit>> = HashMap::new();
    for k in own {
        own_by.entry((k.contig.as_str(), k.strand.as_str())).or_default().push(k);
    }
    let mut order: Vec<&TblHit> = cross.iter().collect();
    order.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap_or(std::cmp::Ordering::Equal));
    let mut kept: Vec<(TblHit, f64)> = Vec::new();
    for h in order {
        if kept.iter().any(|(k, _)| k.contig == h.contig && k.strand == h.strand && same_stretch(k.start, k.end, h.start, h.end)) {
            continue;
        }
        let best = own_by
            .get(&(h.contig.as_str(), h.strand.as_str()))
            .map(|o| o.iter().filter(|r| same_stretch(r.start, r.end, h.start, h.end)).map(|r| r.score).fold(None, |m: Option<f64>, s| Some(m.map_or(s, |m| m.max(s)))))
            .unwrap_or(None)
            .unwrap_or(0.0);
        if h.score - best < MIN_MARGIN {
            continue;
        }
        kept.push((h.clone(), best));
    }
    kept
}

/// A row of organelle_transfers.tsv (`None`: a missing value, written empty).
#[derive(Clone, Debug, Default)]
struct Row {
    species: String,
    organelle: String,
    contig: String,
    start: i64,
    end: i64,
    strand: String,
    method: &'static str,
    name: String,
    score: Option<f64>,
    e_value: Option<f64>,
    coverage: Option<f64>,
    identity: Option<f64>,
    aligned_bp: Option<u64>,
    own_best_score: Option<f64>,
    other_organelle: String,
    other_contig: Option<String>,
    other_start: Option<i64>,
    other_end: Option<i64>,
}

impl Row {
    fn line(&self) -> String {
        let f = |x: Option<f64>| x.map_or(String::new(), repr);
        let i = |x: Option<i64>| x.map_or(String::new(), |v| v.to_string());
        [
            csv_field(&self.species),
            csv_field(&self.organelle),
            csv_field(&self.contig),
            self.start.to_string(),
            self.end.to_string(),
            csv_field(&self.strand),
            self.method.to_string(),
            csv_field(&self.name),
            f(self.score),
            f(self.e_value),
            f(self.coverage),
            f(self.identity),
            self.aligned_bp.map_or(String::new(), |v| v.to_string()),
            f(self.own_best_score),
            csv_field(&self.other_organelle),
            self.other_contig.as_deref().map_or(String::new(), csv_field),
            i(self.other_start),
            i(self.other_end),
        ]
        .join("\t")
    }
}

/// The other organelle's oatkDB models, ready to scan with.
struct CrossDb<'a> {
    fam: &'a str,
    db: ScanDb<'a>,
    abc: mmhm::Alphabet,
    lengths: HashMap<String, usize>,
}

/// cross_search_one: the rows of one assembly; Err (a warning, and "failed") if it can't be
/// searched. The scan's --tblout is kept as <species>.<organelle>.cross.tblout and reused
/// unless `force`.
fn cross_search_one(a: &species::Assembly, organelle: &str, db: &CrossDb<'_>, work: &Path, force: bool) -> Result<Vec<Row>> {
    let own_tblout = work.join(format!("{}.{organelle}.tblout", a.species));
    if !own_tblout.exists() {
        bail!("no gene-calling scan ({}) to compare with", own_tblout.display());
    }
    let tblout = work.join(format!("{}.{organelle}.cross.tblout", a.species));
    if force || !species::done(&tblout) {
        let text = nhmmscan::scan_tblout(&db.db, db.abc, &a.ctg_fasta, db.fam)?;
        crate::denovo::write_atomic(&tblout, &text)?;
    }
    let read = |p: &Path| fs::read_to_string(p).with_context(|| format!("reading {}", p.display()));
    let hits = foreign_hits(&read_tblout(&read(&tblout)?, Some(CROSS_EVALUE))?, &read_tblout(&read(&own_tblout)?, None)?);
    Ok(hits
        .into_iter()
        .map(|(h, best)| Row {
            species: a.species.clone(),
            organelle: organelle.into(),
            coverage: db.lengths.get(&h.model).map(|&m| py_round(1.0f64.min((h.end - h.start) as f64 / m as f64), 3)),
            contig: h.contig,
            start: h.start,
            end: h.end,
            strand: h.strand,
            method: "cross_search",
            name: h.model,
            score: Some(h.score),
            e_value: Some(h.e_value),
            own_best_score: Some(best),
            other_organelle: other(organelle).into(),
            ..Row::default()
        })
        .collect())
}

/// cross_align_one: the rows (both organelles) of one species' pair of assemblies, the plastid
/// contigs searched against the mito contigs.
fn cross_align_one(species: &str, mito: &Path, pltd: &Path, threads: usize) -> Result<Vec<Row>> {
    let genome = mmat::Genome::open(mito).with_context(|| format!("reading {}", mito.display()))?;
    let queries = mmat::Genome::open(pltd).with_context(|| format!("reading {}", pltd.display()))?;
    let mut opts = mmat::search::SearchOptions::for_task(mmat::search::Task::DcMegablast);
    opts.evalue = BLAST_EVALUE;
    opts.max_target_seqs = BLAST_MAX_TARGET_SEQS;
    opts.threads = threads;
    let mut rows = Vec::new();
    mmat::search::search(&queries, &genome, &opts, |_, hits| {
        for h in &hits {
            let a = &h.aln;
            let n = a.counts(&queries, &genome);
            let (ident, length) = (n.matches, n.columns());
            if length < MIN_SHARED_BP || (ident as f64 / length as f64) < MIN_IDENTITY {
                continue;
            }
            // the plastid is the query, on its + strand; strand: the mito stretch's, relative to it
            let strand = if a.reverse { "-" } else { "+" };
            let (q, t) = (queries.name(a.query.seq).to_string(), genome.name(a.target.seq).to_string());
            let (qs, qe, ts, te) = (a.query.start as i64, a.query.end as i64, a.target.start as i64, a.target.end as i64);
            let common = Row {
                species: species.into(),
                method: "cross_align",
                strand: strand.into(),
                identity: Some(py_round(ident as f64 / length as f64, 3)),
                aligned_bp: Some(length),
                ..Row::default()
            };
            rows.push(Row {
                organelle: "mito".into(),
                contig: t.clone(),
                start: ts,
                end: te,
                name: "shared with the plastid".into(),
                other_organelle: "pltd".into(),
                other_contig: Some(q.clone()),
                other_start: Some(qs),
                other_end: Some(qe),
                ..common.clone()
            });
            rows.push(Row {
                organelle: "pltd".into(),
                contig: q,
                start: qs,
                end: qe,
                name: "shared with the mitogenome".into(),
                other_organelle: "mito".into(),
                other_contig: Some(t),
                other_start: Some(ts),
                other_end: Some(te),
                ..common
            });
        }
        Ok(())
    })?;
    Ok(rows)
}

/// find_transfers: the searches asked for over every assembly under the data root `root`,
/// written to analysis/denovo_annotation/results/organelle_transfers.tsv. `cpu`: threads for
/// each search.
///
/// # Errors
/// cross_align without both organelles, an oatkDB database that can't be prepared, or an output
/// that can't be written. An assembly that can't be searched is a warning and counts as failed.
pub fn find_transfers(root: &Path, organelles: &[String], cross_search: bool, cross_align: bool, cpu: usize, qc_status: &[String], force: bool) -> Result<PathBuf> {
    species::check_organelles(organelles)?;
    let qc = species::qc_eligible(root, qc_status)?;
    let work = work_dir(root, "nhmmscan");
    fs::create_dir_all(&work)?;
    let mut found: BTreeMap<&str, Vec<species::Assembly>> = BTreeMap::new();
    for o in organelles {
        found.insert(o.as_str(), species::assemblies(root, o, qc.as_ref())?);
    }
    let mut rows: Vec<Row> = Vec::new();
    if cross_search {
        for organelle in organelles {
            let o = other(organelle);
            let fam = data::fam_path(o).with_context(|| format!("{o}: can't prepare the oatkDB database"))?;
            let fam = fam.to_string_lossy().into_owned();
            let (hmms, _) = mmhm::press::load_models(&fam, true).with_context(|| format!("reading {fam}"))?;
            let Some(abc) = hmms.first().map(|h| h.alphabet) else { bail!("no models in {fam}") };
            let lengths = hmms.iter().map(|h| (h.name.clone(), h.m)).collect();
            let db = CrossDb { fam: &fam, db: ScanDb::new(&hmms, &LongOptions::default())?, abc, lengths };
            let mut counts = Counts::default();
            for a in &found[organelle.as_str()] {
                match cross_search_one(a, organelle, &db, &work, force) {
                    Ok(r) => {
                        rows.extend(r);
                        counts.scanned += 1;
                    }
                    Err(e) => {
                        eprintln!("[warn] cross_search failed for {} ({organelle}): {e:#}", a.species);
                        counts.failed += 1;
                    }
                }
            }
            counts.report("cross_search", organelle, &work);
        }
    }
    if cross_align {
        let mut orgs: Vec<&str> = organelles.iter().map(String::as_str).collect();
        orgs.sort_unstable();
        orgs.dedup();
        if orgs != ["mito", "pltd"] {
            bail!("cross_align needs both organelles");
        }
        let plastids: HashMap<&str, &Path> = found["pltd"].iter().map(|r| (r.species.as_str(), r.ctg_fasta.as_path())).collect();
        let mut counts = Counts::default();
        for m in found["mito"].iter().filter(|r| plastids.contains_key(r.species.as_str())) {
            match cross_align_one(&m.species, &m.ctg_fasta, plastids[m.species.as_str()], cpu) {
                Ok(r) => {
                    rows.extend(r);
                    counts.scanned += 1;
                }
                Err(e) => {
                    eprintln!("[warn] cross_align failed for {}: {e:#}", m.species);
                    counts.failed += 1;
                }
            }
        }
        counts.report("cross_align", "mito+pltd", &work);
    }

    rows.sort_by(|a, b| (&a.species, &a.organelle, &a.contig, a.start, a.method).cmp(&(&b.species, &b.organelle, &b.contig, b.start, b.method)));
    let mut text = COLUMNS.join("\t") + "\n";
    let mut by: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    for r in &rows {
        text += &r.line();
        text.push('\n');
        *by.entry((r.organelle.as_str(), r.method)).or_default() += 1;
    }
    let out = root.join("analysis/denovo_annotation/results/organelle_transfers.tsv");
    fs::create_dir_all(out.parent().unwrap())?;
    fs::write(&out, text).with_context(|| format!("writing {}", out.display()))?;
    let by: Vec<String> = by.iter().map(|((o, m), n)| format!("{o} {m} {n}")).collect();
    eprintln!(
        "[info] organelle_transfers: {} rows -> {}{}",
        rows.len(),
        out.display(),
        if by.is_empty() { String::new() } else { format!(" ({})", by.join(", ")) }
    );
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(model: &str, start: i64, end: i64, score: f64) -> TblHit {
        TblHit { model: model.into(), contig: "c".into(), start, end, strand: "+".into(), e_value: 1e-9, score }
    }

    #[test]
    fn foreign_hits_as_the_python() {
        // psbA (plastid model) with no own model near it stays; rrn16 over the mito's own rrn18,
        // which scores within 10 bits, goes; of two models on one stretch the better is kept
        let cross = [hit("psbA", 100, 1000, 300.0), hit("rrn16", 5000, 6500, 200.0), hit("trnS", 120, 900, 250.0)];
        let own = [hit("rrn18", 5100, 6600, 195.0)];
        let kept = foreign_hits(&cross, &own);
        assert_eq!(kept.len(), 1);
        assert_eq!((kept[0].0.model.as_str(), kept[0].1), ("psbA", 0.0));
        assert!(same_stretch(0, 10, 5, 20));
        assert!(!same_stretch(0, 10, 6, 20));
    }

    #[test]
    fn tblout_read_as_the_python() {
        // target acc query acc hmmfrom hmmto alifrom alito envfrom envto modlen strand E score bias desc
        let t = "# comment\nrbcL - ctg1 - 1 100 1 100 900 801 100 - 1.5e-20 45.3 0.0 -\npsbA - ctg1 - 1 40 1 40 10 50 100 + 0.01 5.0 0.0 -\n";
        let all = read_tblout(t, None).unwrap();
        assert_eq!(all.len(), 2);
        assert_eq!((all[0].start, all[0].end, all[0].strand.as_str(), all[0].score), (800, 900, "-", 45.3));
        assert_eq!(read_tblout(t, Some(1e-5)).unwrap().len(), 1);
    }
}
