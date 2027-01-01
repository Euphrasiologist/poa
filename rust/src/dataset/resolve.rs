//! The read-based gfatk resolve tier (the Python poa's linearize/src/03_recruit_and_resolve.sh and
//! _resolve_one.sh): recruit a species' HiFi reads to its graph's segments (minimap2), align them
//! to the graph (GraphAligner), and resolve the graph into circuits with that read evidence
//! (gfatk 0.9.0 as a library). `resolve` submits one LSF job per target; `resolve-one` is the job.

use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::os::fd::AsRawFd;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{Context, Result, bail};
use flate2::Compression;
use flate2::write::GzEncoder;

use crate::sample_qc::which;

/// The gfatk release this binary links (Cargo.toml pins it), as `gfatk --version` gives it.
const GFATK_VERSION: &str = "0.9.0";
/// Where the Python poa's tool_paths.sh and minimap_utils.py look for minimap2 when it is not on PATH.
pub(crate) const MINIMAP2_DEFAULT: &str = "/software/team301/minimap2/minimap2";
/// Where the Python poa's tool_paths.sh looks for GraphAligner when it is not on PATH.
pub(crate) const GRAPHALIGNER_DEFAULT: &str =
    "/software/treeoflife/shpc/0.1.26/wrapper/quay.io/biocontainers/graphaligner/1.0.19--hdcf5f25_1/bin/GraphAligner";

fn tool(name: &str, default: &str) -> PathBuf {
    which(name).unwrap_or_else(|| PathBuf::from(default))
}

/// samtools' reading of a SEQ character (seq_nt16_table, then seq_nt16_str): IUPAC codes kept,
/// upper case, anything else N.
fn nt16(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'=' => b'=',
        b'0' => b'A',
        b'1' => b'C',
        b'2' => b'G',
        b'3' => b'T',
        b'U' => b'T',
        u @ (b'A' | b'C' | b'M' | b'G' | b'R' | b'S' | b'V' | b'T' | b'W' | b'Y' | b'H' | b'K' | b'D' | b'B' | b'N') => u,
        _ => b'N',
    }
}

/// The complement of an nt16 base (seq_comp_table).
fn nt16_comp(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'M' => b'K',
        b'K' => b'M',
        b'R' => b'Y',
        b'Y' => b'R',
        b'V' => b'B',
        b'B' => b'V',
        b'H' => b'D',
        b'D' => b'H',
        other => other, // = S W N
    }
}

/// `samtools fasta -F 0x904` on SAM text: each primary, mapped alignment as its read, in the
/// read's own orientation, `/1` or `/2` added for READ1 or READ2 alone. Returns the reads written.
fn sam_to_fasta(sam: impl BufRead, out: &mut impl Write) -> Result<u64> {
    let mut n = 0;
    for line in sam.split(b'\n') {
        let line = line?;
        if line.first() == Some(&b'@') || line.is_empty() {
            continue;
        }
        let f: Vec<&[u8]> = line.splitn(11, |&c| c == b'\t').collect();
        if f.len() < 10 {
            bail!("a SAM line with fewer than 11 fields: {}", String::from_utf8_lossy(&line));
        }
        let flag: u32 = std::str::from_utf8(f[1])?.parse().with_context(|| "a SAM FLAG that is not a number")?;
        if flag & 0x904 != 0 {
            continue;
        }
        let mut seq: Vec<u8> = if f[9] == b"*" { Vec::new() } else { f[9].iter().map(|&c| nt16(c)).collect() };
        if flag & 0x10 != 0 {
            seq.reverse();
            seq.iter_mut().for_each(|c| *c = nt16_comp(*c));
        }
        out.write_all(b">")?;
        out.write_all(f[0])?;
        match (flag & 0x40 != 0, flag & 0x80 != 0) {
            (true, false) => out.write_all(b"/1")?,
            (false, true) => out.write_all(b"/2")?,
            _ => {}
        }
        out.write_all(b"\n")?;
        out.write_all(&seq)?;
        out.write_all(b"\n")?;
        n += 1;
    }
    Ok(n)
}

/// This process's stderr sent to a file until dropped (gfatk resolve reports there).
struct StderrTo(i32);

impl StderrTo {
    fn file(f: &File) -> io::Result<StderrTo> {
        io::stderr().flush()?;
        // SAFETY: dup/dup2 on this process's own stderr; each result is checked
        unsafe {
            let saved = libc::dup(2);
            if saved == -1 || libc::dup2(f.as_raw_fd(), 2) == -1 {
                return Err(io::Error::last_os_error());
            }
            Ok(StderrTo(saved))
        }
    }
}

impl Drop for StderrTo {
    fn drop(&mut self) {
        let _ = io::stderr().flush();
        // SAFETY: restores the descriptor saved in `file`, then closes the copy
        unsafe {
            libc::dup2(self.0, 2);
            libc::close(self.0);
        }
    }
}

/// Where resolve-one reads and writes.
pub struct Paths {
    /// meta/file.txt: species, then a read file, tab-separated, a line per file
    pub meta: PathBuf,
    /// minimap2, GraphAligner and gfatk intermediates and logs
    pub work_dir: PathBuf,
    /// ORGANELLE/SPECIES.resolve.fasta and .resolve.version
    pub results_dir: PathBuf,
}

/// _resolve_one.sh: recruit, align and resolve one species' graph. Writes nothing to the results
/// when no read maps to the graph.
pub fn resolve_one(species: &str, organelle: &str, gfa: &Path, p: &Paths, threads: u32) -> Result<()> {
    fs::create_dir_all(&p.work_dir)?;
    fs::create_dir_all(p.results_dir.join(organelle))?;
    let prefix = p.work_dir.join(format!("{species}.{organelle}"));
    let at = |suffix: &str| PathBuf::from(format!("{}{suffix}", prefix.display()));
    println!("[info] {species} ({organelle}): building segment reference from GFA");
    if gfa.extension().is_none_or(|e| e != "gfa") {
        bail!("{}: Input is not a GFA.", gfa.display());
    }
    let input = gfatk::Input::open(gfa).map_err(|e| anyhow::anyhow!("{e}")).with_context(|| format!("reading {}", gfa.display()))?;
    let segs = at(".segs.fasta");
    {
        let mut w = BufWriter::new(File::create(&segs).with_context(|| format!("writing {}", segs.display()))?);
        gfatk::fasta::write_fasta(&input, &mut w).map_err(|e| anyhow::anyhow!("{e}"))?;
        w.flush()?;
    }
    let meta = fs::read_to_string(&p.meta).with_context(|| format!("reading {}", p.meta.display()))?;
    let reads: Vec<String> = meta
        .lines()
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0] == species).then(|| f.get(1).copied().unwrap_or("").to_string())
        })
        .collect();
    if reads.is_empty() {
        bail!("{species} ({organelle}): no raw read files in {}", p.meta.display());
    }
    println!("[info] {species} ({organelle}): recruiting from {} read file(s) (one-pass align+extract)", reads.len());
    let minimap2 = tool("minimap2", MINIMAP2_DEFAULT);
    let mut child = Command::new(&minimap2)
        .args(["-a", "-x", "map-hifi", "-t", &threads.to_string()])
        .arg(&segs)
        .args(&reads)
        .stdout(Stdio::piped())
        .stderr(File::create(at(".recruit.log"))?)
        .spawn()
        .with_context(|| format!("running {}", minimap2.display()))?;
    let recruited = at(".recruited.fasta.gz");
    let n_recruited = {
        let mut gz = GzEncoder::new(BufWriter::new(File::create(&recruited)?), Compression::default());
        let n = sam_to_fasta(BufReader::with_capacity(1 << 20, child.stdout.take().expect("piped")), &mut gz)?;
        gz.finish()?.flush()?;
        n
    };
    let status = child.wait()?;
    if !status.success() {
        bail!("{species} ({organelle}): minimap2 failed ({status}); see {}", at(".recruit.log").display());
    }
    // what samtools fasta reports
    fs::write(at(".extract.log"), format!("[M::bam2fq_mainloop] discarded 0 singletons\n[M::bam2fq_mainloop] processed {n_recruited} reads\n"))?;
    println!("[info] {species} ({organelle}): recruited {n_recruited} reads");
    if n_recruited == 0 {
        eprintln!("[warn] {species} ({organelle}): zero reads recruited - nothing maps to this graph, skipping GraphAligner/resolve");
        return Ok(());
    }
    println!("[info] {species} ({organelle}): running GraphAligner");
    let gaf = at(".gaf");
    let graphaligner = tool("GraphAligner", GRAPHALIGNER_DEFAULT);
    let status = Command::new(&graphaligner)
        .arg("-g")
        .arg(gfa)
        .arg("-f")
        .arg(&recruited)
        .arg("-a")
        .arg(&gaf)
        .args(["-x", "vg", "-t", &threads.to_string()])
        .stdout(File::create(at(".ga.out"))?)
        .stderr(File::create(at(".ga.err"))?)
        .status()
        .with_context(|| format!("running {}", graphaligner.display()))?;
    if !status.success() {
        bail!("{species} ({organelle}): GraphAligner failed ({status}); see {}", at(".ga.err").display());
    }
    let n_aligned = fs::read(&gaf).map_or(0, |b| b.iter().filter(|&&c| c == b'\n').count());
    println!("[info] {species} ({organelle}): {n_aligned} read alignments in GAF");
    println!("[info] {species} ({organelle}): running gfatk resolve");
    let out_path = p.results_dir.join(organelle).join(format!("{species}.resolve.fasta"));
    let g = gfatk::Gfa::new(input).map_err(|e| anyhow::anyhow!("{e}")).with_context(|| format!("reading {}", gfa.display()))?;
    let mut options = gfatk::resolve::Options::new(&gaf);
    options.name = gfa.file_stem().map(|s| s.to_string_lossy().into_owned());
    {
        let mut out = BufWriter::new(File::create(&out_path).with_context(|| format!("writing {}", out_path.display()))?);
        let log = File::create(at(".resolve.log"))?;
        let _stderr = StderrTo::file(&log)?;
        gfatk::resolve::resolve(&g, &options, &mut out).map_err(|e| anyhow::anyhow!("{e}")).context("gfatk resolve")?;
        out.flush()?;
    }
    fs::write(p.results_dir.join(organelle).join(format!("{species}.resolve.version")), format!("{GFATK_VERSION}\n"))?;
    println!("[ok] {species} ({organelle}): done -> {}", out_path.display());
    Ok(())
}

/// How resolve submits its jobs.
pub struct Submit {
    /// the targets resolve-targets wrote
    pub targets: PathBuf,
    /// meta/file.txt
    pub meta: PathBuf,
    /// threads per job
    pub threads: u32,
    /// memory per job, MB
    pub mem_mb: u32,
    /// LSF queue
    pub queue: String,
    /// submit only the first N targets (0: all)
    pub limit: usize,
}

/// 03_recruit_and_resolve.sh: one LSF job (`poa dataset resolve-one`) per target whose resolve
/// FASTA is missing or older than its graph and that isn't queued already.
pub fn submit(root: &Path, s: &Submit) -> Result<()> {
    let analysis = root.join("analysis/linearize");
    let (work, results, logs) = (analysis.join("work"), analysis.join("results/resolve"), analysis.join("logs"));
    if !s.targets.is_file() {
        bail!("targets not found: {} (run poa dataset resolve-targets first)", s.targets.display());
    }
    if !s.meta.is_file() {
        bail!("meta not found: {}", s.meta.display());
    }
    for d in [&work, &results, &logs] {
        fs::create_dir_all(d)?;
    }
    let exe = std::env::current_exe().context("finding this poa binary")?;
    let text = fs::read_to_string(&s.targets).with_context(|| format!("reading {}", s.targets.display()))?;
    let (mut submitted, mut skipped) = (0, 0);
    for line in text.lines().skip(1) {
        let mut f = line.splitn(3, '\t');
        let (species, organelle, gfa) = (f.next().unwrap_or(""), f.next().unwrap_or(""), f.next().unwrap_or(""));
        if species.is_empty() {
            continue;
        }
        if s.limit > 0 && submitted >= s.limit {
            break;
        }
        let out = results.join(organelle).join(format!("{species}.resolve.fasta"));
        let mtime = |p: &Path| fs::metadata(p).and_then(|m| m.modified()).ok();
        if let (Some(o), Some(g)) = (mtime(&out), mtime(Path::new(gfa)))
            && o > g
        {
            skipped += 1;
            continue;
        }
        let name = format!("linearize_resolve.{species}.{organelle}");
        let queued = Command::new("bjobs").args(["-J", &name]).stdout(Stdio::null()).stderr(Stdio::null()).status().is_ok_and(|st| st.success());
        if queued {
            println!("[SKIP] {species} ({organelle}): already queued/running as {name}");
            skipped += 1;
            continue;
        }
        let mem = s.mem_mb.to_string();
        let status = Command::new("bsub")
            .args(["-J", &name, "-n", &s.threads.to_string(), "-q", &s.queue])
            .arg(format!("-Rspan[hosts=1] select[mem>{mem}] rusage[mem={mem}]"))
            .arg(format!("-M{mem}"))
            .arg("-o")
            .arg(logs.join(format!("{species}.{organelle}.out")))
            .arg("-e")
            .arg(logs.join(format!("{species}.{organelle}.err")))
            .arg(&exe)
            .args(["dataset", "resolve-one", species, organelle, gfa])
            .arg("--meta")
            .arg(&s.meta)
            .arg("--work-dir")
            .arg(&work)
            .arg("--results-dir")
            .arg(&results)
            .args(["--threads", &s.threads.to_string()])
            .status()
            .context("running bsub")?;
        if !status.success() {
            bail!("bsub failed for {species} ({organelle}): {status}");
        }
        println!("[SUBMIT] {species} ({organelle})");
        submitted += 1;
    }
    println!("[DONE] submitted={submitted} skipped={skipped}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sam_records_come_out_as_samtools_fasta_writes_them() {
        // samtools 1.24 `fasta -F 0x904` writes exactly this for the same SAM
        let sam = b"@HD\tVN:1.6\n@SQ\tSN:u1\tLN:100\n\
            r1\t0\tu1\t1\t60\t4M\t*\t0\t0\tACgt\t*\n\
            r2\t16\tu1\t1\t60\t4M\t*\t0\t0\tAACR\t*\n\
            r3\t256\tu1\t1\t60\t4M\t*\t0\t0\tAAAA\t*\n\
            r4\t4\t*\t0\t0\t*\t*\t0\t0\tCCCC\t*\n\
            r5\t2048\tu1\t1\t60\t4M\t*\t0\t0\tGGGG\t*\n\
            r6\t65\tu1\t1\t60\t4M\t*\t0\t0\tTTXT\t*\n";
        let mut out = Vec::new();
        assert_eq!(sam_to_fasta(&sam[..], &mut out).unwrap(), 3);
        assert_eq!(String::from_utf8(out).unwrap(), ">r1\nACGT\n>r2\nYGTT\n>r6/1\nTTNT\n");
    }
}
