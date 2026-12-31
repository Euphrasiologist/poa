//! nhmmscan of each assembly against its organelle's oatkDB database, on mmhm; the hits kept
//! and turned into GFF as denovo_annotation/nhmmscan.py and nhmmscan_gff.py do (themselves
//! ports of filter_tblout 0.1.1 and hmm_to_gff 0.1.1: single-precision arithmetic, Rust's
//! number formatting).
//!
//! Output: analysis/denovo_annotation/work/nhmmscan/<species>.<organelle>.{tblout,filtered.tblout,gff}

use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result, bail};
use mmhm::pipeline::longtarget::LongOptions;
use mmhm::pipeline::nhmmscan::ScanDb;
use mmhm::tblout::{self, Query};

use super::{work_dir, write_atomic};
use crate::species::{self, Counts};
use crate::{data, pyfmt};

const COVERAGE: f32 = 0.8;
/// hmm_to_gff's own E-value floor (np.float32(1e-05))
const GFF_MAX_EVALUE: f64 = 1e-05;
// nhmmscan --tblout columns (0-based, whitespace-split)
const TARGET: usize = 0;
const QUERY: usize = 2;
const ENV_FROM: usize = 8;
const ENV_TO: usize = 9;
const STRAND: usize = 11;
const EVALUE: usize = 12;
const SCORE: usize = 13;

pub fn run(root: &Path, organelles: &[String], evalue: &str, qc_status: &[String], force: bool) -> Result<()> {
    species::check_organelles(organelles)?;
    let qc = species::qc_eligible(root, qc_status)?;
    let wd = work_dir(root, "nhmmscan");
    std::fs::create_dir_all(&wd)?;
    for organelle in organelles {
        let fam = data::fam_path(organelle).with_context(|| format!("{organelle}: can't prepare the oatkDB database"))?;
        if !fam.exists() {
            eprintln!("[warn] {organelle}: no oatkDB database at {} - skipping", fam.display());
            continue;
        }
        let fam_s = fam.to_string_lossy().into_owned();
        let (hmms, _) = mmhm::press::load_models(&fam_s, true).with_context(|| format!("reading {fam_s}"))?;
        let lengths: HashMap<String, usize> = hmms.iter().map(|h| (h.name.clone(), h.m)).collect();
        let Some(abc) = hmms.first().map(|h| h.alphabet) else { bail!("no models in {fam_s}") };
        let db = ScanDb::new(&hmms, &LongOptions::default())?;
        let mut counts = Counts::default();
        for a in species::assemblies(root, organelle, qc.as_ref())? {
            let stem = wd.join(format!("{}.{organelle}", a.species));
            let gff = stem.with_extension(format!("{organelle}.gff"));
            if !force && species::done(&gff) {
                counts.skipped += 1;
                continue;
            }
            match scan_one(&db, abc, &a.ctg_fasta, &fam_s, &lengths, evalue) {
                Ok((tbl, filtered, gff_text)) => {
                    write_atomic(&stem.with_extension(format!("{organelle}.tblout")), &tbl)?;
                    write_atomic(&stem.with_extension(format!("{organelle}.filtered.tblout")), filtered.as_bytes())?;
                    write_atomic(&gff, gff_text.as_bytes())?;
                    counts.scanned += 1;
                }
                Err(e) => {
                    eprintln!("[warn] nhmmscan failed for {} ({organelle}): {e:#}", a.species);
                    counts.failed += 1;
                }
            }
        }
        counts.report("run_nhmmscan", organelle, &wd);
    }
    Ok(())
}

/// (the --tblout text, the filtered tblout, the GFF) for one assembly.
fn scan_one(
    db: &ScanDb,
    abc: mmhm::Alphabet,
    fasta: &Path,
    fam: &str,
    lengths: &HashMap<String, usize>,
    evalue: &str,
) -> Result<(Vec<u8>, String, String)> {
    let tbl = scan_tblout(db, abc, fasta, fam)?;
    let text = String::from_utf8(tbl.clone()).context("tblout is not UTF-8")?;
    let (filtered, gff) = filter_and_convert(&text, lengths, evalue)?;
    Ok((tbl, filtered, gff))
}

/// The `nhmmscan --tblout` text of one assembly's contigs against the models of `db` (read from
/// `fam`, named in the tblout's tail), every hit nhmmscan reports by default.
///
/// # Errors
/// An unreadable FASTA, or a failed search.
pub(crate) fn scan_tblout(db: &ScanDb, abc: mmhm::Alphabet, fasta: &Path, fam: &str) -> Result<Vec<u8>> {
    let fasta_s = fasta.to_string_lossy();
    let seqs = mmhm::seqfile::read_fasta_threads(&fasta_s, abc, mmhm::seqfile::decode_threads(rayon::current_num_threads()))?;
    let mut tbl = Vec::new();
    for (i, (sq, res)) in seqs.iter().zip(db.search(&seqs)).enumerate() {
        let q = Query { name: &sq.name, acc: None };
        tblout::targets_scan(&mut tbl, &q, &res?, i == 0)?;
    }
    tblout::tail_scan(&mut tbl, "nhmmscan", &fasta_s, fam, "poa stage nhmmscan ", ".", "-")?;
    Ok(tbl)
}

/// nhmmscan_gff.filter_and_convert: the tblout's lines with an E-value below `evalue` (comment
/// lines too, verbatim), and the GFF3 of those at or below 1e-5.
pub fn filter_and_convert(tblout: &str, lengths: &HashMap<String, usize>, evalue: &str) -> Result<(String, String)> {
    let threshold = pyfmt::np_f32(evalue).with_context(|| format!("bad E-value {evalue}"))?;
    let max_e = GFF_MAX_EVALUE as f32;
    let mut kept = String::new();
    let mut records: Vec<(Vec<&str>, f32)> = Vec::new();
    for line in tblout.split_inclusive('\n') {
        if line.starts_with('#') || line.trim().is_empty() {
            kept += line;
            continue;
        }
        let f: Vec<&str> = line.split_whitespace().collect();
        let field = |i: usize| f.get(i).copied().with_context(|| format!("short tblout line: {line:?}"));
        let e = pyfmt::np_f32(field(EVALUE)?).with_context(|| format!("bad E-value in {line:?}"))?;
        if !(e < threshold) {
            continue;
        }
        kept += line;
        if e > max_e {
            continue;
        }
        records.push((f, e));
    }
    let mut rows: Vec<(String, i64, String)> = Vec::new();
    for (n, (f, e)) in records.iter().enumerate() {
        let (target, seqid) = (f[TARGET], f[QUERY]);
        let a: i64 = f[ENV_FROM].parse()?;
        let b: i64 = f[ENV_TO].parse()?;
        let (start, end) = (a.min(b), a.max(b));
        let feature = if target.contains("trn") {
            "tRNA"
        } else if target.contains("rrn") {
            "rRNA"
        } else {
            "gene"
        };
        let len = *lengths.get(target).with_context(|| format!("no model {target} in the database"))?;
        let ratio = (end - start) as f32 / len as f32;
        let coverage = if ratio < COVERAGE { format!("partial:{:.2}", (ratio * 100.0f32) as f64) } else { "full".into() };
        let score = pyfmt::np_f32(f[SCORE]).with_context(|| format!("bad score {}", f[SCORE]))?;
        let strand = &f[STRAND][..1];
        let attrs = format!("target_name={target};ID={seqid}_{};coverage={coverage};e_value={e:.2e}", n + 1);
        rows.push((seqid.to_string(), start, format!("{seqid}\toatkDB\t{feature}\t{start}\t{end}\t{score}\t{strand}\t.\t{attrs}")));
    }
    rows.sort_by(|x, y| (&x.0, x.1).cmp(&(&y.0, y.1))); // stable
    let mut gff = String::from("##gff-version 3\n");
    for (_, _, r) in rows {
        gff += &r;
        gff.push('\n');
    }
    Ok((kept, gff))
}
