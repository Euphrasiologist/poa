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
    /// the run's assembly graph, if it has a non-empty one
    pub gfa: Option<PathBuf>,
}

/// species_discovery.SpeciesFiles: the run a species directory holds (the best of its run
/// prefixes) and that run's non-empty files.
#[derive(Debug, Clone)]
pub struct SpeciesFiles {
    pub species: String,
    pub run_prefix: String,
    pub ctg_fasta: Option<PathBuf>,
    pub gfa: Option<PathBuf>,
    pub ctg_bed: Option<PathBuf>,
    pub bed: Option<PathBuf>,
    pub annot: Option<PathBuf>,
    /// how many run prefixes the directory holds
    pub n_candidates: usize,
}

impl SpeciesFiles {
    /// SpeciesFiles.status: ok (has contigs), no_ctg_fasta (a graph only) or missing_gfa.
    pub fn status(&self) -> &'static str {
        if self.ctg_fasta.is_some() {
            "ok"
        } else if self.gfa.is_some() {
            "no_ctg_fasta"
        } else {
            "missing_gfa"
        }
    }
}

fn size_if_nonempty(p: &Path) -> Option<u64> {
    fs::metadata(p).ok().map(|m| m.len()).filter(|&n| n > 0)
}

/// species_discovery.resolve_species: the run prefix with the most of the four files, then the
/// biggest contig FASTA, then the newest GFA (the first such prefix in sorted order), with its
/// non-empty files; none for a missing directory or one with no run.
pub fn resolve_files(dir: &Path, organelle: &str) -> Result<Option<SpeciesFiles>> {
    if !dir.is_dir() {
        return Ok(None);
    }
    let suf = |k: &str| match k {
        "gfa" => format!(".{organelle}.gfa"),
        "ctg_bed" => format!(".{organelle}.ctg.bed"),
        "ctg_fasta" => format!(".{organelle}.ctg.fasta"),
        "bed" => format!(".{organelle}.bed"),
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
    let file = |k: &str| Some(dir.join(format!("{p}{}", suf(k)))).filter(|f| size_if_nonempty(f).is_some());
    Ok(Some(SpeciesFiles {
        species: dir.file_name().unwrap().to_string_lossy().into_owned(),
        run_prefix: p.clone(),
        ctg_fasta: file("ctg_fasta"),
        gfa: file("gfa"),
        ctg_bed: file("ctg_bed"),
        bed: file("bed"),
        annot: file("annot"),
        n_candidates: prefixes.len(),
    }))
}

/// species_discovery.discover_all with a species filter, for the dataset stages: every species
/// directory under the organelle's data root, by name, with its run (None if it has none:
/// status missing_gfa, no candidates).
pub fn discover_dirs(
    root: &Path,
    organelle: &str,
    filter: Option<&HashSet<String>>,
) -> Result<Vec<(String, Option<SpeciesFiles>)>> {
    let data = root.join("data").join(data_dir(organelle));
    let mut dirs: Vec<PathBuf> = fs::read_dir(&data)
        .with_context(|| format!("reading {}", data.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_dir())
        .collect();
    dirs.sort();
    let mut out = Vec::new();
    for d in dirs {
        let name = d.file_name().unwrap_or_default().to_string_lossy().into_owned();
        if filter.is_some_and(|f| !f.contains(&name)) {
            continue;
        }
        let files = resolve_files(&d, organelle)?;
        if let Some(f) = files.as_ref().filter(|f| f.n_candidates > 1) {
            eprintln!("[warn] {name} ({organelle}): {} candidate runs; selected run prefix '{}'", f.n_candidates, f.run_prefix);
        }
        out.push((name, files));
    }
    Ok(out)
}

/// species_discovery.load_species_list: the names in a file, one per line, blank lines and
/// lines starting with '#' left out.
pub fn load_species_list(path: &Path) -> Result<HashSet<String>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).map(|l| l.trim().to_string()).collect())
}

/// The assembly in a species directory if its run has a non-empty contig FASTA (status ok).
pub fn resolve_species(dir: &Path, organelle: &str) -> Result<Option<Assembly>> {
    Ok(resolve_files(dir, organelle)?.and_then(assembly))
}

fn assembly(f: SpeciesFiles) -> Option<Assembly> {
    let ctg_fasta = f.ctg_fasta?;
    Some(Assembly { species: f.species, ctg_fasta, gfa: f.gfa })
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

/// species_discovery.discover_all: every species directory's run under the organelle's data
/// root, by species name (a missing data root is an error, as in the Python).
pub fn discover_all(root: &Path, organelle: &str) -> Result<Vec<SpeciesFiles>> {
    let data = root.join("data").join(data_dir(organelle));
    let mut dirs: Vec<PathBuf> = fs::read_dir(&data)
        .with_context(|| format!("reading {}", data.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_dir())
        .collect();
    dirs.sort();
    let mut out = Vec::new();
    for d in dirs {
        out.extend(resolve_files(&d, organelle)?);
    }
    Ok(out)
}

/// targets.assemblies: the assemblies of `organelle` under the data root, by species name.
pub fn assemblies(root: &Path, organelle: &str, qc: Option<&HashSet<(String, String)>>) -> Result<Vec<Assembly>> {
    Ok(discover_all(root, organelle)?
        .into_iter()
        .filter_map(assembly)
        .filter(|a| qc.is_none_or(|q| q.contains(&(a.species.clone(), organelle.to_string()))))
        .collect())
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
