//! One GFF per assembly from the three scans' (denovo_annotation/combined_gff.py).
//!
//! Output: analysis/denovo_annotation/results/gff/<species>.<organelle>.gff

use std::path::Path;

use anyhow::Result;

use super::write_atomic;
use crate::species;

/// work/ subdirectories, in the order their lines go in (before the sort by position)
const SOURCES: [&str; 3] = ["nhmmscan", "trnascan", "barrnap"];

fn gff_data_lines(path: &Path) -> Result<Vec<String>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    Ok(std::fs::read_to_string(path)?
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(String::from)
        .collect())
}

/// (seqid, start), or (seqid, 0) if the start isn't a number
fn sort_key(line: &str) -> (&str, u64) {
    let f: Vec<&str> = line.split('\t').collect();
    let start = f.get(3).filter(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())).and_then(|s| s.parse().ok());
    (f[0], start.unwrap_or(0))
}

pub fn run(root: &Path, organelles: &[String], force: bool) -> Result<()> {
    species::check_organelles(organelles)?;
    let work = root.join("analysis/denovo_annotation/work");
    let out_dir = root.join("analysis/denovo_annotation/results/gff");
    std::fs::create_dir_all(&out_dir)?;
    for organelle in organelles {
        let mut n_written = 0;
        for a in species::assemblies(root, organelle, None)? {
            let out = out_dir.join(format!("{}.{organelle}.gff", a.species));
            if !force && species::done(&out) {
                continue;
            }
            let mut lines = Vec::new();
            for s in SOURCES {
                lines.extend(gff_data_lines(&work.join(s).join(format!("{}.{organelle}.gff", a.species)))?);
            }
            if lines.is_empty() {
                continue;
            }
            lines.sort_by(|x, y| sort_key(x).cmp(&sort_key(y))); // stable
            write_atomic(&out, format!("##gff-version 3\n{}\n", lines.join("\n")).as_bytes())?;
            n_written += 1;
        }
        eprintln!("[info] build_combined_gff: {organelle}: {n_written} species -> {}", out_dir.display());
    }
    Ok(())
}
