//! `poa run`: annotate one sample's mitochondrial and/or plastid assembly (run.py).
//!
//! Takes the contig FASTA of each organelle, optionally with its assembly graph (GFA), builds a
//! data root in OUTDIR/work and runs the stages on it in this process:
//!
//! ```text
//! gene calling (nhmmscan, rRNA, tRNAscan-SE; combined GFF; gene calls) -> editing -> spliced genes
//!   -> unitig map + linearization QC (with a GFA) -> low-depth paths (with a mito GFA)
//!   -> transfers (--cross-search / --cross-align) -> GFF export -> QC
//! ```
//!
//! Each stage's output goes to OUTDIR/logs/<stage>.log; a stage fails if it returns an error or
//! its log reports a failure (`failed=N`, `[err]`, ` failed for `). A gene across the origin of a
//! circular contig without a graph is annotated with the origin moved (origin.rs), and the
//! output mapped back onto the input.
//!
//! Output: OUTDIR/<name>.<organelle>.gff, <name>.<organelle>.unitig.gff (with a GFA),
//! <name>.qc.tsv, tables/, logs/, and work/ (the data root).

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, Write};
use std::os::fd::AsRawFd;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;
use std::time::Instant;

use anyhow::{Context, Result, bail};
use regex::Regex;

use crate::origin::{self, ExonContigs};
use crate::{denovo, editing, gff, low_depth, sample_qc, splicing, transfers, unitig_coords};

/// a stage that reports failures this way failed, even with exit status 0
static FAILURE_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"failed=[1-9]|\[err\]| failed for ").unwrap());
/// per-stage result tables copied to OUTDIR/tables/
const TABLES: [&str; 13] = [
    "denovo_annotation/results/gene_calls.tsv",
    "denovo_annotation/results/organelle_transfers.tsv",
    "editing/results/edited_gene_calls.tsv",
    "editing/results/predicted_edits.tsv",
    "editing/results/frameshifts.tsv",
    "editing/results/lineage.tsv",
    "trans_splicing/results/reconstructed_genes.tsv",
    "trans_splicing/results/reconstructed_exons.tsv",
    "trans_splicing/results/reconstructed_junctions.tsv",
    "trans_splicing/results/reconstructed_frameshifts.tsv",
    "trans_splicing/results/reconstructed_edits.tsv",
    "unitig_coords/results/linearization_qc.tsv",
    "qc_basic_stats/results/low_depth_paths.tsv",
];
const EVERY_QC: [&str; 3] = ["pass", "flag", "fail"];

/// What `poa run` is asked to do (its command-line options).
#[derive(Clone, Debug)]
pub struct RunArgs {
    pub mito: Option<PathBuf>,
    pub mito_gfa: Option<PathBuf>,
    pub pltd: Option<PathBuf>,
    pub pltd_gfa: Option<PathBuf>,
    pub outdir: PathBuf,
    pub name: Option<String>,
    pub lineage: String,
    pub genus: Option<String>,
    pub threads: usize,
    pub force: bool,
    pub cross_search: bool,
    pub cross_align: bool,
    pub trnascan_full: bool,
}

fn data_dir(organelle: &str) -> &'static str {
    crate::species::data_dir(organelle)
}

/// default_name: the file name up to its first '.', characters other than letters, digits, '_'
/// and '-' made '_' ("sample" if nothing is left).
fn default_name(path: &Path) -> String {
    let file = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let stem = file.split('.').next().unwrap_or("");
    let name: String = stem.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' || c == '-' { c } else { '_' }).collect();
    if name.is_empty() { "sample".into() } else { name }
}

/// NAME_RE: letters, digits, '_' and '-' (Python's `$` lets one final newline through).
fn good_name(name: &str) -> bool {
    let n = name.strip_suffix('\n').unwrap_or(name);
    !n.is_empty() && n.chars().all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
}

fn check_input(src: &Path) -> Result<()> {
    if !src.is_file() {
        bail!("no such file: {}", src.display());
    }
    if fs::metadata(src)?.len() == 0 {
        bail!("empty input: {}", src.display());
    }
    Ok(())
}

/// stage_input: one input copied into the data root, decompressed if it ends in .gz.
fn stage_input(src: &Path, dst: &Path) -> Result<()> {
    let mut fin: Box<dyn io::Read> = Box::new(io::BufReader::new(File::open(src).with_context(|| format!("reading {}", src.display()))?));
    if src.extension().is_some_and(|e| e == "gz") {
        fin = Box::new(flate2::read::MultiGzDecoder::new(fin));
    }
    let mut fout = io::BufWriter::new(File::create(dst).with_context(|| format!("writing {}", dst.display()))?);
    io::copy(&mut fin, &mut fout).with_context(|| format!("copying {} to {}", src.display(), dst.display()))?;
    fout.flush()?;
    if fs::metadata(dst)?.len() == 0 {
        bail!("empty input: {}", src.display());
    }
    Ok(())
}

/// This process's stdout and stderr (fds 1 and 2, so the programs a stage runs too) sent to a
/// file until dropped (run.py's fds_to).
struct Redirect {
    saved: [i32; 2],
}

impl Redirect {
    fn to(file: &File) -> io::Result<Redirect> {
        io::stdout().flush()?;
        io::stderr().flush()?;
        // SAFETY: dup/dup2 on this process's own descriptors; each result is checked
        unsafe {
            let saved = [libc::dup(1), libc::dup(2)];
            if saved.contains(&-1) {
                return Err(io::Error::last_os_error());
            }
            for fd in [1, 2] {
                if libc::dup2(file.as_raw_fd(), fd) == -1 {
                    return Err(io::Error::last_os_error());
                }
            }
            Ok(Redirect { saved })
        }
    }
}

impl Drop for Redirect {
    fn drop(&mut self) {
        let _ = io::stdout().flush();
        let _ = io::stderr().flush();
        // SAFETY: restores the descriptors saved in `to`, then closes the copies
        unsafe {
            libc::dup2(self.saved[0], 1);
            libc::dup2(self.saved[1], 2);
            libc::close(self.saved[0]);
            libc::close(self.saved[1]);
        }
    }
}

/// A stage that failed, with the end of its log.
#[derive(Debug)]
struct StageFailed(String);

type Stage<'a> = (&'static str, Box<dyn Fn() -> Result<()> + 'a>);

/// `f` on a pool of `n` threads (the stage's rayon work, and the threads it reports using).
fn in_pool<T: Send>(n: usize, f: impl FnOnce() -> Result<T> + Send) -> Result<T> {
    rayon::ThreadPoolBuilder::new().num_threads(n.max(1)).build()?.install(f)
}

/// run_stage: `stage()` with its output going to logs/<label>.log.
fn run_stage(label: &str, stage: &dyn Fn() -> Result<()>, logs: &Path) -> Result<std::result::Result<(), StageFailed>> {
    let log_path = logs.join(format!("{label}.log"));
    let t0 = Instant::now();
    eprint!("[poa] {label} ...");
    let mut fh = File::create(&log_path).with_context(|| format!("writing {}", log_path.display()))?;
    let outcome = {
        let _r = Redirect::to(&fh).context("sending the stage's output to its log")?;
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(stage))
    };
    let failed = match outcome {
        Ok(Ok(())) => false,
        Ok(Err(e)) => {
            writeln!(fh, "[err] {e:#}")?;
            true
        }
        Err(_) => {
            writeln!(fh, "[err] the stage panicked (above)")?;
            true
        }
    };
    drop(fh);
    let text = fs::read_to_string(&log_path).unwrap_or_default();
    if failed || FAILURE_RE.is_match(&text) {
        eprintln!(" FAILED");
        let lines: Vec<&str> = text.lines().collect();
        let tail = lines[lines.len().saturating_sub(20)..].join("\n");
        return Ok(Err(StageFailed(format!("{label} failed; last lines of {}:\n{tail}", log_path.display()))));
    }
    eprintln!(" done ({:.0}s)", t0.elapsed().as_secs_f64());
    Ok(Ok(()))
}

/// {organelle: {contig: offset}} in the order the organelles were moved.
type Moved = Vec<(String, BTreeMap<String, i64>)>;

fn get_mut<'a>(m: &'a mut Moved, o: &str) -> &'a mut BTreeMap<String, i64> {
    if let Some(i) = m.iter().position(|(x, _)| x == o) {
        &mut m[i].1
    } else {
        m.push((o.to_string(), BTreeMap::new()));
        &mut m.last_mut().unwrap().1
    }
}

struct Sample<'a> {
    work: &'a Path,
    name: &'a str,
    gene_calls: &'a Path,
    gfas: &'a [&'a str],
}

impl Sample<'_> {
    fn fasta(&self, o: &str) -> PathBuf {
        self.work.join("data").join(data_dir(o)).join(self.name).join(format!("{}.{o}.ctg.fasta", self.name))
    }

    /// move_origins: genes called at both ends of a circular contig move that contig's origin
    /// into its longest gene-free stretch; the offsets of the contigs moved (on the contigs as
    /// they were); `prior`: offsets already applied, so the new origin is reported on the input.
    fn move_origins(&self, orgs: &[&str], prior: &Moved) -> Result<Moved> {
        let mut moved = Moved::new();
        for &o in orgs {
            let fasta = self.fasta(o);
            let info = origin::contigs(&fasta)?;
            let calls = origin::read_calls(self.gene_calls, o, self.name)?;
            let split = origin::split_genes(&calls, &info);
            if split.is_empty() {
                continue;
            }
            let place = split.iter().map(|(c, g)| format!("{} on {c}", g.join(", "))).collect::<Vec<_>>().join("; ");
            if self.gfas.contains(&o) {
                eprintln!("[poa] warning: {o}: {place} run(s) across the contig's origin and stay split - the unitig map needs the assembler's origin");
                continue;
            }
            let offsets: BTreeMap<String, i64> = split
                .keys()
                .map(|c| {
                    let on: Vec<&origin::Call> = calls.iter().filter(|k| &k.contig == c).collect();
                    (c.clone(), origin::new_origin(&on, info[c].0))
                })
                .collect();
            origin::rotate_fasta(&fasta, &offsets)?;
            let before = prior.iter().find(|(x, _)| x == o).map(|(_, m)| m);
            let to = offsets
                .iter()
                .map(|(c, k)| format!("{c} position {}", (before.and_then(|m| m.get(c)).copied().unwrap_or(0) + k).rem_euclid(info[c].0) + 1))
                .collect::<Vec<_>>()
                .join(", ");
            eprintln!("[poa] {o}: {place} run(s) across the contig's origin; annotating with the origin moved to {to}, output mapped back to the input");
            moved.push((o.to_string(), offsets));
        }
        Ok(moved)
    }

    /// compose_offsets: `moved` followed by `again` as one offset per contig from the input.
    fn compose_offsets(&self, moved: &Moved, again: &Moved) -> Result<Moved> {
        let mut out = moved.clone();
        for (o, offsets) in again {
            let lengths = origin::contigs(&self.fasta(o))?;
            let m = get_mut(&mut out, o);
            for (c, k) in offsets {
                let v = m.get(c).copied().unwrap_or(0) + k;
                m.insert(c.clone(), v.rem_euclid(lengths[c].0));
            }
        }
        Ok(out)
    }

    /// unrotate_outputs: OUTDIR's GFFs and tables mapped from the moved origins back onto the
    /// input contigs.
    fn unrotate_outputs(&self, out: &Path, moved: &Moved) -> Result<()> {
        let tables = out.join("tables");
        let exons = ExonContigs::read(&tables.join("reconstructed_exons.tsv"))?;
        for (o, offsets) in moved {
            let lengths = origin::contigs(&self.fasta(o))?.into_iter().map(|(c, (n, _))| (c, n)).collect();
            origin::unrotate_gff(&out.join(format!("{}.{o}.gff", self.name)), offsets, &lengths)?;
            // --cross-align: the other organelle's GFF says where its shared stretches lie in this one
            let other = out.join(format!("{}.{}.gff", self.name, if o == "mito" { "pltd" } else { "mito" }));
            if other.exists() {
                origin::unrotate_other_regions(&other, offsets, &lengths)?;
            }
            // reconstructed_edits finds its contigs in reconstructed_exons, so first
            for t in std::iter::once("reconstructed_edits.tsv").chain(origin::TABLE_COORDS.iter().map(|t| t.0)) {
                let p = tables.join(t);
                if p.exists() {
                    origin::unrotate_table(&p, o, offsets, &lengths, exons.as_ref())?;
                }
            }
        }
        Ok(())
    }
}

/// What the gene-calling stages need (Copy, so each stage's closure owns one).
#[derive(Clone, Copy)]
struct Ctx<'a> {
    work: &'a Path,
    orgs: &'a [String],
    qc: &'a [String],
    threads: usize,
    trnascan_full: bool,
}

/// scans: the gene-calling scans `names` of organelles `of`, then the combined GFFs of `of` and
/// the gene calls of every organelle.
fn scan_stages<'a>(c: Ctx<'a>, names: &[&'static str], of: Vec<String>, force: bool) -> Vec<Stage<'a>> {
    let cpu = (c.threads / of.len().max(1)).max(1);
    let mut v: Vec<Stage<'a>> = Vec::new();
    for &n in names {
        let of = of.clone();
        let f: Box<dyn Fn() -> Result<()> + 'a> = match n {
            "nhmmscan" => Box::new(move || in_pool(cpu, || denovo::nhmmscan::run(c.work, &of, "1e-5", c.qc, force))),
            "trnascan" => Box::new(move || denovo::trnascan::run(c.work, &of, cpu, c.qc, force, c.trnascan_full)),
            _ => Box::new(move || in_pool(cpu, || denovo::rrna::run(c.work, &of, "1e-5", c.qc, force))),
        };
        v.push((n, f));
    }
    v.push(("combined_gff", Box::new(move || denovo::combined::run(c.work, &of, force))));
    v.push(("gene_calls", Box::new(move || denovo::gene_calls::run(c.work, c.orgs))));
    v
}

/// run: annotate one sample; the exit status (1 if a stage failed). Bad input is an error.
///
/// # Errors
/// No contig FASTA, a graph without its FASTA, a bad name, an empty or missing input, an existing
/// OUTDIR/work without `force`, or a failure outside the stages (writing the outputs).
pub fn run(a: &RunArgs) -> Result<u8> {
    let inputs = [("mito", &a.mito, &a.mito_gfa), ("pltd", &a.pltd, &a.pltd_gfa)];
    let fastas: Vec<(&str, &PathBuf)> = inputs.iter().filter_map(|(o, f, _)| f.as_ref().map(|f| (*o, f))).collect();
    let gfas: Vec<(&str, &PathBuf)> = inputs.iter().filter_map(|(o, _, g)| g.as_ref().map(|g| (*o, g))).collect();
    if fastas.is_empty() {
        bail!("give --mito and/or --pltd (contig FASTA)");
    }
    for (o, _) in &gfas {
        if !fastas.iter().any(|(f, _)| f == o) {
            bail!("--{o}-gfa needs --{o}: poa annotates contigs, and the graph alone doesn't say which path through it is the genome");
        }
    }
    let name = a.name.clone().unwrap_or_else(|| default_name(fastas[0].1));
    if !good_name(&name) {
        bail!("--name may only contain letters, digits, '_' and '-': {name:?}");
    }
    for (_, p) in fastas.iter().chain(&gfas) {
        check_input(p)?;
    }
    if a.cross_align && fastas.len() < 2 {
        bail!("--cross-align aligns the plastid to the mitogenome: give both --mito and --pltd");
    }

    // Path.resolve(): symlinks resolved where the path exists
    let out = fs::canonicalize(&a.outdir).or_else(|_| std::path::absolute(&a.outdir))?;
    let (work, logs) = (out.join("work"), out.join("logs"));
    if work.exists() {
        if !a.force {
            bail!("{} exists - pass --force to replace it", work.display());
        }
        fs::remove_dir_all(&work).with_context(|| format!("removing {}", work.display()))?;
    }
    fs::create_dir_all(&logs).with_context(|| format!("creating {}", logs.display()))?;
    let staged = (|| -> Result<()> {
        for (o, fa) in &fastas {
            let d = work.join("data").join(data_dir(o)).join(&name);
            fs::create_dir_all(&d)?;
            stage_input(fa, &d.join(format!("{name}.{o}.ctg.fasta")))?;
            if let Some((_, g)) = gfas.iter().find(|(x, _)| x == o) {
                stage_input(g, &d.join(format!("{name}.{o}.gfa")))?;
            }
        }
        Ok(())
    })();
    if let Err(e) = staged {
        let _ = fs::remove_dir_all(&work);
        return Err(e);
    }
    fs::create_dir_all(work.join("analysis/qc_basic_stats/results"))?;

    let orgs: Vec<&str> = fastas.iter().map(|(o, _)| *o).collect();
    let org_names: Vec<String> = orgs.iter().map(|o| o.to_string()).collect();
    let gfa_orgs: Vec<&str> = gfas.iter().map(|(o, _)| *o).collect();
    let per_job = (a.threads / orgs.len()).max(1);
    let threads = a.threads.max(1);
    let every_qc: Vec<String> = EVERY_QC.iter().map(|s| s.to_string()).collect();
    let gene_calls = work.join("analysis/denovo_annotation/results/gene_calls.tsv");
    let sample = Sample { work: &work, name: &name, gene_calls: &gene_calls, gfas: &gfa_orgs };
    let (w, gc, qc): (&Path, &Path, &[String]) = (&work, &gene_calls, &every_qc);
    let ctx = Ctx { work: w, orgs: &org_names, qc, threads, trnascan_full: a.trnascan_full };

    let mut stages: Vec<Stage<'_>> = vec![
        ("editing", Box::new(|| in_pool(threads, || editing::run(w, &org_names, Some(gc), &a.lineage)))),
        ("trans_splicing", Box::new(|| in_pool(threads, || splicing::run(w, &org_names, Some(gc), &a.lineage)))),
    ];
    if !gfas.is_empty() {
        stages.push(("unitig_map", Box::new(|| unitig_coords::build_unitig_maps(w, &org_names, qc, false))));
        stages.push(("linearization_qc", Box::new(|| unitig_coords::linearization_qc(w, &org_names))));
    }
    if gfa_orgs.contains(&"mito") {
        stages.push(("low_depth_paths", Box::new(|| low_depth::low_depth_paths(w, None))));
    }
    if a.cross_search || a.cross_align {
        stages.push((
            "transfers",
            Box::new(|| in_pool(per_job, || transfers::find_transfers(w, &org_names, a.cross_search, a.cross_align, per_job, qc, false).map(|_| ()))),
        ));
    }
    stages.push(("gff_export", Box::new(|| gff::run(w, &org_names, Some(gc)))));
    stages.push(("qc", Box::new(|| sample_qc::sample_qc(w, &org_names, Some(gc), a.genus.as_deref()))));

    let graph = if gfa_orgs.is_empty() { String::new() } else { format!(" (+ graph: {})", gfa_orgs.join(", ")) };
    eprintln!("[poa] {name}: {}{graph}; output in {}", orgs.join(", "), out.display());

    let to_strings = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<String>>();
    let mut moved = Moved::new();
    let result = (|| -> Result<std::result::Result<(), StageFailed>> {
        macro_rules! go {
            ($list:expr) => {
                for (label, f) in $list {
                    if let Err(e) = run_stage(label, &*f, &logs)? {
                        return Ok(Err(e));
                    }
                }
            };
        }
        // gene calling: a gene across a circular contig's origin is looked for first in the
        // nhmmscan and rRNA calls, so tRNAscan-SE runs once, on the contigs as they will be
        // annotated; only an organelle whose origin moved is scanned again
        let movable: Vec<&str> = orgs.iter().copied().filter(|o| !gfa_orgs.contains(o)).collect();
        go!(scan_stages(ctx, &["nhmmscan", "rrna"], to_strings(&orgs), false));
        moved = if movable.is_empty() { Moved::new() } else { sample.move_origins(&movable, &Moved::new())? };
        if !moved.is_empty() {
            go!(scan_stages(ctx, &["nhmmscan", "rrna"], moved.iter().map(|(o, _)| o.clone()).collect(), true));
        }
        go!(scan_stages(ctx, &["trnascan"], to_strings(&orgs), true));
        // a tRNA only tRNAscan-SE calls can still run across an origin, the input's or the new
        // one: move that origin, and scan that organelle again
        let again = sample.move_origins(&orgs, &moved)?;
        if !again.is_empty() {
            moved = sample.compose_offsets(&moved, &again)?;
            go!(scan_stages(ctx, &["nhmmscan", "trnascan", "rrna"], again.iter().map(|(o, _)| o.clone()).collect(), true));
        }
        go!(stages.iter().map(|(l, f)| (*l, f)));
        Ok(Ok(()))
    })()?;
    if let Err(StageFailed(e)) = result {
        eprintln!("[err] {e}");
        return Ok(1);
    }

    let results = work.join("analysis/gff_export/results");
    let mut written = Vec::new();
    for o in &orgs {
        for (src, dst) in [
            (results.join(format!("{name}.{o}.gff")), out.join(format!("{name}.{o}.gff"))),
            (results.join("unitig").join(format!("{name}.{o}.unitig.gff")), out.join(format!("{name}.{o}.unitig.gff"))),
        ] {
            if src.exists() {
                fs::copy(&src, &dst).with_context(|| format!("copying {} to {}", src.display(), dst.display()))?;
                written.push(dst);
            }
        }
        if !out.join(format!("{name}.{o}.gff")).exists() {
            eprintln!("[err] gff_export wrote no {o} GFF ({})", results.display());
            return Ok(1);
        }
    }
    fs::create_dir_all(out.join("tables"))?;
    for rel in TABLES {
        let src = work.join("analysis").join(rel);
        if src.exists() {
            fs::copy(&src, out.join("tables").join(src.file_name().unwrap()))?;
        }
    }
    if !moved.is_empty() {
        sample.unrotate_outputs(&out, &moved)?;
    }
    for path in &written {
        let n = fs::read_to_string(path)?.lines().filter(|l| l.contains("\tgene\t")).count();
        eprintln!("[poa] {}: {n} genes", path.file_name().unwrap().to_string_lossy());
    }
    let qc_src = work.join("analysis/qc_basic_stats/results/sample_qc.tsv");
    if qc_src.exists() {
        let qc_out = out.join(format!("{name}.qc.tsv"));
        fs::copy(&qc_src, &qc_out)?;
        report_qc(&qc_out)?;
    }
    Ok(0)
}

/// The QC lines `poa run` ends with: each organelle's status, and its frameshifts.
fn report_qc(qc: &Path) -> Result<()> {
    static PAREN: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"\([^)]*\)").unwrap());
    let t = unitig_coords::Table::read(qc)?;
    let file = qc.file_name().unwrap().to_string_lossy();
    for r in &t.rows {
        let cell = |c: &str| t.get(r, c).unwrap_or("");
        let why = if cell("status_reasons").is_empty() { String::new() } else { format!(" ({})", cell("status_reasons")) };
        let skipped = PAREN.replace_all(cell("not_assessed"), "").replace(';', ", ");
        let skipped = if skipped.is_empty() { String::new() } else { format!("; not assessed: {skipped}") };
        eprintln!("[poa] QC {}: {}{why}{skipped} -> {file}", cell("organelle"), cell("status"));
        if !matches!(t.get(r, "n_frameshifts"), None | Some("") | Some("0")) {
            let place: Vec<String> = cell("frameshifted_genes")
                .split(',')
                .map(|g| match g.split_once(':') {
                    Some((g, n)) if !n.is_empty() && n != "0" => format!("{g} (in {n} DToL)"),
                    Some((g, _)) => g.to_string(),
                    None => g.to_string(),
                })
                .collect();
            eprintln!(
                "[poa] frameshifts {}: {}, {} not seen in DToL - {} -> tables/frameshifts.tsv",
                cell("organelle"),
                cell("n_frameshifts"),
                cell("n_new_frameshifts"),
                place.join(", ")
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_as_the_python() {
        assert_eq!(default_name(Path::new("/x/Arabidopsis_thaliana.mito.ctg.fasta.gz")), "Arabidopsis_thaliana");
        assert_eq!(default_name(Path::new("a b+c.fa")), "a_b_c");
        assert_eq!(default_name(Path::new(".hidden.fa")), "sample");
        assert!(good_name("Poa_annua-2") && good_name("x\n") && !good_name("a b") && !good_name(""));
    }
}
