//! tRNA genes: tRNAscan-SE -O -I --mid on each assembly (denovo_annotation/trnascan.py), run
//! by mmhm-trnascan, mmhm's port of tRNAscan-SE 2.0.12 (the same output, byte for byte), which
//! is linked into poa. It reads the models and settings of an installed tRNAscan-SE through its
//! configuration file: $TRNASCAN_CONF, else the team301 one, as the Python poa.
//!
//! Each scan runs in a child process (`poa tRNAscan-SE ARGS`, hidden), as the Python poa runs
//! tRNAscan-SE: its messages are captured (mmhm-trnascan writes them to the process's stderr)
//! and quoted only if it fails, a scan is stopped after 30 minutes, and no state of one scan
//! can reach the next.
//!
//! Output: analysis/denovo_annotation/work/trnascan/<species>.<organelle>.gff

use std::ffi::OsString;
use std::io::Read;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use anyhow::{Context, Result};

use super::work_dir;
use crate::species::{self, Counts};

pub const DEFAULT_CONF: &str = "/software/team301/tRNAscan-SE/tRNAscan-SE.conf";
/// trnascan.scan_one's subprocess timeout
const TIMEOUT: Duration = Duration::from_secs(1800);

pub fn conf() -> String {
    std::env::var("TRNASCAN_CONF").unwrap_or_else(|_| DEFAULT_CONF.to_string())
}

pub fn run(root: &Path, organelles: &[String], threads: usize, qc_status: &[String], force: bool, full: bool) -> Result<()> {
    species::check_organelles(organelles)?;
    let qc = species::qc_eligible(root, qc_status)?;
    let wd = work_dir(root, "trnascan");
    std::fs::create_dir_all(&wd)?;
    let exe = std::env::current_exe().context("can't find poa's own binary to run tRNAscan-SE")?;
    for organelle in organelles {
        let mut counts = Counts::default();
        for a in species::assemblies(root, organelle, qc.as_ref())? {
            let out = wd.join(format!("{}.{organelle}.gff", a.species));
            if !force && species::done(&out) {
                counts.skipped += 1;
                continue;
            }
            match scan_one(&exe, &a.ctg_fasta, &out, threads, full) {
                Ok(()) => counts.scanned += 1,
                Err(msg) => {
                    eprintln!("[warn] tRNAscan-SE failed for {} ({organelle}): {msg}", a.species);
                    counts.failed += 1;
                }
            }
        }
        counts.report("run_trnascan", organelle, &wd);
    }
    Ok(())
}

/// trnascan.scan_one: tRNAscan-SE with poa's options on one assembly; on failure, the first 300
/// characters of what it wrote to stderr (or why it couldn't run).
fn scan_one(exe: &Path, fasta: &Path, out: &Path, threads: usize, full: bool) -> std::result::Result<(), String> {
    let conf = conf();
    let mut args: Vec<OsString> = Vec::new();
    if Path::new(&conf).exists() {
        args.extend(["-c".into(), conf.into()]);
    }
    args.extend(["-O".into(), "-I".into()]);
    if !full {
        args.push("--mid".into());
    }
    // -Q: overwrite without asking (tRNAscan-SE prompts if its output exists)
    args.extend(["-Q".into(), "--thread".into(), threads.max(1).to_string().into()]);
    args.extend([fasta.as_os_str().to_owned(), "-j".into(), out.as_os_str().to_owned()]);
    let mut child = Command::new(exe)
        .arg("tRNAscan-SE")
        .args(&args)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| format!("can't run {}: {e}", exe.display()))?;
    let mut pipe = child.stderr.take().expect("stderr is piped");
    let reader = std::thread::spawn(move || {
        let mut b = Vec::new();
        let _ = pipe.read_to_end(&mut b);
        b
    });
    let start = Instant::now();
    let status = loop {
        match child.try_wait() {
            Ok(Some(s)) => break Some(s),
            Ok(None) if start.elapsed() > TIMEOUT => {
                let _ = child.kill();
                let _ = child.wait();
                break None;
            }
            Ok(None) => std::thread::sleep(Duration::from_millis(20)),
            Err(e) => return Err(format!("waiting for tRNAscan-SE: {e}")),
        }
    };
    let stderr = String::from_utf8_lossy(&reader.join().unwrap_or_default()).into_owned();
    let first_300 = || stderr.trim().chars().take(300).collect::<String>();
    match status {
        None => Err(format!("timed out after {} s", TIMEOUT.as_secs())),
        Some(s) if !s.success() || !out.exists() => Err(first_300()),
        Some(_) => Ok(()),
    }
}

/// `poa tRNAscan-SE ARGS`: mmhm-trnascan on ARGS, as tRNAscan-SE 2.0.12 would run them; its
/// exit status.
pub fn trnascan_se(args: Vec<OsString>) -> i32 {
    let args = args.into_iter().map(OsString::into_encoded_bytes).collect();
    let mut run = mmhm_trnascan::run::Run::new();
    let code = match run.main(args) {
        Ok(c) => c,
        Err(d) => {
            run.io.err(&d.msg);
            d.code
        }
    };
    run.io.flush_stdout();
    code
}
