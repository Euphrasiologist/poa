//! `poa check`: what `poa run` needs that is not in the binary. The Python poa's check lists
//! HMMER, tRNAscan-SE, orfedit, transsplice, gfatk and BLAST+; this binary has all of those in it,
//! so the one external program left is minimap2, which the QC table's cross-organelle check runs
//! (without it that check reads "not assessed"). It also unpacks the embedded references into the
//! cache, as the first `poa run` would, and says where they are.

use std::process::Command;

use crate::{data, sample_qc};

/// External programs: (command, version flag, what needs it).
const OPTIONAL: &[(&str, &str, &str)] =
    &[("minimap2", "--version", "the QC cross-organelle check, poa run with --mito and --pltd")];

/// The first line a program prints for its version flag (stdout, else stderr), up to 60
/// characters; empty if it cannot be run.
fn tool_version(cmd: &std::path::Path, flag: &str) -> String {
    let Ok(out) = Command::new(cmd).arg(flag).output() else { return String::new() };
    let text = if out.stdout.iter().any(|b| !b.is_ascii_whitespace()) { out.stdout } else { out.stderr };
    String::from_utf8_lossy(&text).trim().lines().next().unwrap_or("").chars().take(60).collect()
}

/// Prints the report; the exit code is 1 if the embedded references cannot be unpacked (a
/// missing optional program is not a failure).
pub fn check() -> u8 {
    let mut ok = true;
    println!("poa {}", env!("CARGO_PKG_VERSION"));
    println!("external programs (optional):");
    for (cmd, flag, why) in OPTIONAL {
        match sample_qc::which(cmd) {
            Some(p) => println!("  ok       {cmd:13} {}", tool_version(&p, flag)),
            None => println!("  -        {cmd:13} not found ({why})"),
        }
    }
    println!("embedded references:");
    for organelle in ["mito", "pltd"] {
        match data::fam_path(organelle) {
            Ok(p) => println!("  ok       {:13} {}", format!("{organelle} oatkDB"), p.display()),
            Err(e) => {
                ok = false;
                println!("  FAILED   {:13} {e:#}", format!("{organelle} oatkDB"));
            }
        }
    }
    match data::pipeline_dir() {
        Ok(p) => println!("  ok       {:13} {}", "profiles", p.display()),
        Err(e) => {
            ok = false;
            println!("  FAILED   {:13} {e:#}", "profiles");
        }
    }
    println!("{}", if ok { "all good" } else { "the references could not be unpacked: is the cache directory ($POA_CACHE, else $XDG_CACHE_HOME/poa or ~/.cache/poa) writable?" });
    if ok { 0 } else { 1 }
}
