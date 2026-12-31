//! Which assemblies a stage runs on: common/species_discovery.py, common/qc_gate.py and
//! denovo_annotation/targets.py of the Python poa.

use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::UNIX_EPOCH;

use anyhow::{Context, Result, bail};

pub const ORGANELLES: [&str; 2] = ["mito", "pltd"];

/// The organelle's directory under data/.
pub fn data_dir(organelle: &str) -> &'static str {
    if organelle == "mito" { "mito" } else { "plastid" }
}

pub fn check_organelles(organelles: &[String]) -> Result<()> {
    let mut unknown: Vec<&str> =
        organelles.iter().map(String::as_str).filter(|o| !ORGANELLES.contains(o)).collect();
    unknown.sort();
    if !unknown.is_empty() {
        bail!("unknown organelle(s) {unknown:?}; expected {ORGANELLES:?}");
    }
    Ok(())
}

/// An assembly to scan (species_discovery.SpeciesFiles with status ok).
#[derive(Debug, Clone)]
pub struct Assembly {
    pub species: String,
    pub ctg_fasta: PathBuf,
}

fn size_if_nonempty(p: &Path) -> Option<u64> {
    fs::metadata(p).ok().map(|m| m.len()).filter(|&n| n > 0)
}

/// species_discovery.resolve_species: the run prefix with the most of the four files, then the
/// biggest contig FASTA, then the newest GFA (the first such prefix in sorted order); the
/// assembly if that prefix has a non-empty contig FASTA (none for a missing directory).
pub fn resolve_species(dir: &Path, organelle: &str) -> Result<Option<Assembly>> {
    if !dir.is_dir() {
        return Ok(None);
    }
    let suf = |k: &str| match k {
        "gfa" => format!(".{organelle}.gfa"),
        "ctg_bed" => format!(".{organelle}.ctg.bed"),
        "ctg_fasta" => format!(".{organelle}.ctg.fasta"),
        _ => format!(".annot_{organelle}.txt"),
    };
    let mut prefixes = Vec::new();
    for e in fs::read_dir(dir).with_context(|| format!("reading {}", dir.display()))? {
        let name = e?.file_name().to_string_lossy().into_owned();
        for k in ["gfa", "ctg_fasta"] {
            if let Some(p) = name.strip_suffix(&suf(k)) {
                prefixes.push(p.to_string());
            }
        }
    }
    prefixes.sort();
    prefixes.dedup();
    let score = |p: &str| {
        let path = |k: &str| dir.join(format!("{p}{}", suf(k)));
        let n = ["gfa", "ctg_fasta", "ctg_bed", "annot"].iter().filter(|k| size_if_nonempty(&path(k)).is_some()).count();
        let fasta = size_if_nonempty(&path("ctg_fasta")).unwrap_or(0);
        let mtime = fs::metadata(path("gfa"))
            .and_then(|m| m.modified())
            .ok()
            .and_then(|t| t.duration_since(UNIX_EPOCH).ok())
            .map_or(0.0, |d| d.as_secs_f64());
        (n, fasta, mtime)
    };
    let mut best: Option<(&String, (usize, u64, f64))> = None;
    for p in &prefixes {
        let s = score(p);
        if best.as_ref().is_none_or(|(_, b)| s.partial_cmp(b) == Some(std::cmp::Ordering::Greater)) {
            best = Some((p, s));
        }
    }
    let Some((p, _)) = best else { return Ok(None) };
    let fasta = dir.join(format!("{p}{}", suf("ctg_fasta")));
    Ok(size_if_nonempty(&fasta).map(|_| Assembly {
        species: dir.file_name().unwrap().to_string_lossy().into_owned(),
        ctg_fasta: fasta,
    }))
}

/// qc_gate.qc_eligible_species: the (species, organelle) pairs whose status in
/// analysis/qc_basic_stats/results/qc_summary.tsv is one of `statuses`; None if there is no
/// such table (no filtering).
pub fn qc_eligible(root: &Path, statuses: &[String]) -> Result<Option<HashSet<(String, String)>>> {
    let path = root.join("analysis/qc_basic_stats/results/qc_summary.tsv");
    if !path.exists() {
        eprintln!("[warn] missing {} - not filtering by QC status", path.display());
        return Ok(None);
    }
    let text = fs::read_to_string(&path)?;
    let mut lines = text.lines();
    let cols: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let at = |c: &str| cols.iter().position(|x| *x == c).with_context(|| format!("{}: no {c} column", path.display()));
    let (s, o, st) = (at("species")?, at("organelle")?, at("status")?);
    let mut out = HashSet::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > s.max(o).max(st) && statuses.iter().any(|x| x == f[st]) {
            out.insert((f[s].to_string(), f[o].to_string()));
        }
    }
    Ok(Some(out))
}

/// targets.assemblies: the assemblies of `organelle` under the data root, by species name.
pub fn assemblies(root: &Path, organelle: &str, qc: Option<&HashSet<(String, String)>>) -> Result<Vec<Assembly>> {
    let data = root.join("data").join(data_dir(organelle));
    let mut dirs: Vec<PathBuf> = fs::read_dir(&data)
        .with_context(|| format!("reading {}", data.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_dir())
        .collect();
    dirs.sort();
    let mut out = Vec::new();
    for d in dirs {
        if let Some(a) = resolve_species(&d, organelle)?
            && qc.is_none_or(|q| q.contains(&(a.species.clone(), organelle.to_string())))
        {
            out.push(a);
        }
    }
    Ok(out)
}

/// The counts targets.report logs, in its words ("failed=N" with N > 0 fails a stage of poa run).
#[derive(Default, Debug)]
pub struct Counts {
    pub scanned: usize,
    pub skipped: usize,
    pub failed: usize,
}

impl Counts {
    pub fn report(&self, label: &str, organelle: &str, work_dir: &Path) {
        eprintln!(
            "[info] {label}: {organelle}: scanned={} skipped={} failed={} -> {}",
            self.scanned,
            self.skipped,
            self.failed,
            work_dir.display()
        );
    }
}

/// True if `path` is there and not empty (a scan's output that a run without --force keeps).
pub fn done(path: &Path) -> bool {
    size_if_nonempty(path).is_some()
}
