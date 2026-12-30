//! rRNA genes: nhmmer (mmhm) with poa's plant rRNA models, reported as barrnap 0.9 run as
//! `barrnap --kingdom plant` reports them (denovo_annotation/rrna.py and rrna_nhmmer.py).
//!
//! Output: analysis/denovo_annotation/work/barrnap/<species>.<organelle>.gff

use std::path::Path;

use anyhow::{Context, Result, bail};
use mmhm::pipeline::longtarget::LongOptions;
use mmhm::pipeline::{Thresh, ltstream};
use mmhm::tblout::{self, Query};
use mmhm::{Hmm, HmmReader};

use super::{work_dir, write_atomic};
use crate::data;
use crate::species::{self, Counts};

/// barrnap's model lengths
const LENG: &[(&str, i64)] = &[
    ("5S_rRNA", 119),
    ("5S_rRNA_all_life", 120),
    ("16S_rRNA", 1585),
    ("23S_rRNA", 3232),
    ("5_8S_rRNA", 156),
    ("18S_rRNA", 1869),
    ("28S_rRNA", 2912),
    ("12S_rRNA", 954),
];
/// int(1.2 * the longest)
const MAXLEN: usize = 3878;
const LENCUTOFF: f64 = 0.8;
const REJECT: f64 = 0.25;
const SOURCE: &str = "barrnap:0.9";

pub fn run(root: &Path, organelles: &[String], evalue: &str, qc_status: &[String], force: bool) -> Result<()> {
    species::check_organelles(organelles)?;
    let qc = species::qc_eligible(root, qc_status)?;
    let wd = work_dir(root, "barrnap");
    std::fs::create_dir_all(&wd)?;
    let mut reader = HmmReader::new(data::PLANT_HMM);
    let mut hmms: Vec<Hmm> = Vec::new();
    while let Some(h) = reader.read()? {
        hmms.push(h);
    }
    let e: f64 = evalue.parse().with_context(|| format!("bad E-value {evalue}"))?;
    let opts = LongOptions { rep: Thresh::E(e), w_length: Some(MAXLEN), ..LongOptions::default() };
    for organelle in organelles {
        let mut counts = Counts::default();
        for a in species::assemblies(root, organelle, qc.as_ref())? {
            let out = wd.join(format!("{}.{organelle}.gff", a.species));
            if !force && species::done(&out) {
                counts.skipped += 1;
                continue;
            }
            match call_rrna(&hmms, &a.ctg_fasta, &opts) {
                Ok(gff) => {
                    write_atomic(&out, gff.as_bytes())?;
                    counts.scanned += 1;
                }
                Err(e) => {
                    eprintln!("[warn] rRNA calling failed for {} ({organelle}): {e:#}", a.species);
                    counts.failed += 1;
                }
            }
        }
        counts.report("run_barrnap", organelle, &wd);
    }
    Ok(())
}

/// rrna_nhmmer.call_rrna: the GFF3 of the rRNA genes in `fasta`.
fn call_rrna(hmms: &[Hmm], fasta: &Path, opts: &LongOptions) -> Result<String> {
    let abc = hmms.first().map(|h| h.alphabet).context("no rRNA models")?;
    let results = ltstream::nhmmer_stream(hmms, &fasta.to_string_lossy(), abc, opts)?;
    let mut tbl = Vec::new();
    for (i, (hmm, res)) in hmms.iter().zip(results).enumerate() {
        let q = Query { name: &hmm.name, acc: hmm.acc.as_deref() };
        tblout::targets_long(&mut tbl, &q, &res?, i == 0)?;
    }
    tblout_to_gff(&String::from_utf8(tbl).context("tblout is not UTF-8")?)
}

/// rrna_nhmmer.tblout_to_gff
pub fn tblout_to_gff(tblout: &str) -> Result<String> {
    let mut feats: Vec<(&str, i64, String)> = Vec::new();
    for line in tblout.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let x: Vec<&str> = line.split_whitespace().collect();
        if x.len() < 8 || x[6].is_empty() || !x[6].bytes().all(|b| b.is_ascii_digit()) {
            bail!("bad line in nhmmer output - {line}");
        }
        let (a, b): (i64, i64) = (x[6].parse()?, x[7].parse()?);
        let (begin, end, strand) = if a < b { (a, b, '+') } else { (b, a, '-') };
        let (seqid, gene) = (x[0], x[2]);
        let score = x.get(12).copied().unwrap_or(".");
        let Some(&(_, leng)) = LENG.iter().find(|(g, _)| *g == gene) else {
            bail!("Detected unknown gene '{gene}' in scan");
        };
        let prod = gene.replacen("_r", " ribosomal ", 1).replacen("5_8", "5.8", 1);
        let length = end - begin + 1;
        if length < (REJECT * leng as f64) as i64 {
            continue;
        }
        let mut tags = format!("Name={gene};product={prod}");
        if length < (LENCUTOFF * leng as f64) as i64 {
            let pct = ((100 * length) as f64 / leng as f64) as i64;
            tags = format!("Name={gene};product={prod} (partial);note=aligned only {pct} percent of the {prod}");
        }
        feats.push((seqid, begin, format!("{seqid}\t{SOURCE}\trRNA\t{begin}\t{end}\t{score}\t{strand}\t.\t{tags}")));
    }
    feats.sort_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1))); // stable
    let mut gff = String::from("##gff-version 3\n");
    for (_, _, f) in feats {
        gff += &f;
        gff.push('\n');
    }
    Ok(gff)
}
