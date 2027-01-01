//! The built binary's command line: version, help, `poa check`, a closed pipe and bad input.
//! `poa run` itself is checked against the Python poa by the golden harness (dev/rustport/).

use std::io::Read;
use std::path::PathBuf;
use std::process::{Command, Stdio};

fn poa() -> Command {
    Command::new(env!("CARGO_BIN_EXE_poa"))
}

/// A cache directory of the test's own, so `poa check` never touches ~/.cache/poa. Each unpack
/// is about 1,800 files, so the tests delete it when done.
fn cache(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    d
}

#[test]
fn version_and_help() {
    let out = poa().arg("--version").output().unwrap();
    assert!(out.status.success());
    assert_eq!(String::from_utf8_lossy(&out.stdout), format!("poa {}\n", env!("CARGO_PKG_VERSION")));
    let help = String::from_utf8(poa().arg("--help").output().unwrap().stdout).unwrap();
    for shown in ["run", "check", "dataset"] {
        assert!(help.contains(&format!("  {shown} ")), "{shown} missing from --help:\n{help}");
    }
    // the harness's single stages, the tRNAscan-SE the tRNA stage runs, and pipeline-dir stay hidden
    for hidden in ["stage", "tRNAscan-SE", "pipeline-dir"] {
        assert!(!help.contains(hidden), "{hidden} shown in --help:\n{help}");
    }
}

#[test]
fn every_dataset_step_parses() {
    let help = String::from_utf8(poa().args(["dataset", "--help"]).output().unwrap().stdout).unwrap();
    let steps = [
        "qc",
        "gfa-stats",
        "contig-stats",
        "gene-matrix",
        "core-genes",
        "qc-summary",
        "qc-reference",
        "linear",
        "resolve-targets",
        "resolve-summary",
        "resolve",
        "resolve-one",
        "promote",
        "reannotate",
        "restore",
    ];
    for step in steps {
        assert!(help.contains(&format!("  {step} ")), "{step} missing from dataset --help:\n{help}");
        let out = poa().args(["dataset", step, "--help"]).output().unwrap();
        assert!(out.status.success(), "dataset {step} --help failed: {}", String::from_utf8_lossy(&out.stderr));
    }
    // reannotate needs its promotion log, resolve-one its species, organelle and graph
    assert!(!poa().args(["dataset", "reannotate"]).output().unwrap().status.success());
    assert!(!poa().args(["dataset", "resolve-one", "Sp"]).output().unwrap().status.success());
}

#[test]
fn check_unpacks_the_references() {
    let dir = cache("cache_check");
    // an empty PATH: minimap2 not found, or found only where `poa dataset` also looks (the Python
    // poa's default path, which exists on the farm this was written on)
    let out = poa().arg("check").env("POA_CACHE", &dir).env("PATH", "").output().unwrap();
    let text = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "{text}");
    let line = text.lines().find(|l| l.contains("minimap2")).expect("a minimap2 line");
    let at_default = std::path::Path::new("/software/team301/minimap2/minimap2").is_file();
    let expected = if at_default { "(not on PATH: /software/team301/minimap2/minimap2, for poa dataset only)" } else { "not found" };
    assert!(line.contains(expected), "{text}");
    assert!(text.trim_end().ends_with("all good"), "{text}");
    assert!(dir.join("oatkdb/viridiplantae_mito_v20250217/viridiplantae_mito_v20250217.fam").is_file());
    assert!(dir.join("oatkdb/viridiplantae_pltd_v20260928/viridiplantae_pltd_v20260928.fam").is_file());
    let pipeline = std::fs::read_dir(&dir)
        .unwrap()
        .flatten()
        .find(|e| e.file_name().to_string_lossy().starts_with("pipeline-"))
        .expect("an unpacked pipeline directory")
        .path();
    assert!(pipeline.join(".complete").is_file());
    assert!(pipeline.join("qc_basic_stats/reference/core_genes.tsv").is_file());
    // a second run finds them unpacked
    let again = poa().arg("check").env("POA_CACHE", &dir).env("PATH", "").output().unwrap();
    assert_eq!(again.stdout, out.stdout);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn closed_pipe_ends_quietly() {
    let dir = cache("cache_pipe");
    let mut child = poa()
        .arg("check")
        .env("POA_CACHE", &dir)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // read nothing: close the pipe at once, as `| head -0` would
    drop(child.stdout.take());
    let mut err = String::new();
    child.stderr.take().unwrap().read_to_string(&mut err).unwrap();
    child.wait().unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(!err.contains("panicked"), "{err}");
}

#[test]
fn missing_input_is_a_usage_error() {
    let out = poa().args(["run", "--mito", "no/such/file.fasta", "-o", "unused"]).output().unwrap();
    // exit 2, as click's Path(exists=True) gives in the Python poa
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("File 'no/such/file.fasta' does not exist."));
    assert!(!std::path::Path::new("unused").exists());
}
