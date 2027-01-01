//! The reference data poa embeds, and where it is unpacked: the repository's data/ (oatkDB, the
//! rRNA models, and under data/pipeline/ the reference files build.rs packs). Ported from
//! common/oatkdb.py and denovo_annotation/rrna_nhmmer.py of the Python poa (up to 0.4.0).

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};

/// oatkDB's gene-family databases (see data/oatkdb/NOTICE).
const MITO_FAM: (&str, &[u8]) = (
    "viridiplantae_mito_v20250217",
    include_bytes!("../../data/oatkdb/viridiplantae_mito_v20250217.fam.gz"),
);
const PLTD_FAM: (&str, &[u8]) = (
    "viridiplantae_pltd_v20260928",
    include_bytes!("../../data/oatkdb/viridiplantae_pltd_v20260928.fam.gz"),
);
/// barrnap's bacterial 16S/23S/5S models and Rfam's RF00001 (see data/rrna/NOTICE).
pub const PLANT_HMM: &[u8] = include_bytes!("../../data/rrna/plant.hmm");
/// The reference files of data/pipeline/ the port reads (build.rs), and a hash of them.
const PIPELINE_GZ: &[u8] = include_bytes!(concat!(env!("OUT_DIR"), "/pipeline.bin.gz"));
const PIPELINE_HASH: &str = include_str!(concat!(env!("OUT_DIR"), "/pipeline.hash"));
/// Written last into an unpacked pipeline directory.
const COMPLETE: &str = ".complete";

/// $POA_CACHE, else $XDG_CACHE_HOME/poa, else ~/.cache/poa (as the Python poa).
pub fn cache_dir() -> PathBuf {
    if let Some(d) = std::env::var_os("POA_CACHE").filter(|d| !d.is_empty()) {
        return d.into();
    }
    let base = std::env::var_os("XDG_CACHE_HOME")
        .filter(|d| !d.is_empty())
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(&std::env::var_os("HOME").unwrap_or_default()).join(".cache"));
    base.join("poa")
}

/// The organelle's oatkDB .fam: $OATKDB_MITO_FAM / $OATKDB_PLTD_FAM if set, else the embedded
/// one, unpacked once into the cache as the Python poa does (into a temporary directory, then
/// renamed, so parallel runs never see half a file). mmhm reads the text; it needs no hmmpress.
pub fn fam_path(organelle: &str) -> Result<PathBuf> {
    let (env, (name, gz)) = if organelle == "mito" { ("OATKDB_MITO_FAM", MITO_FAM) } else { ("OATKDB_PLTD_FAM", PLTD_FAM) };
    if let Some(p) = std::env::var_os(env).filter(|p| !p.is_empty()) {
        return Ok(p.into());
    }
    let dest = cache_dir().join("oatkdb").join(name);
    let fam = dest.join(format!("{name}.fam"));
    if fam.exists() {
        return Ok(fam);
    }
    let mut text = Vec::new();
    flate2::read::GzDecoder::new(gz).read_to_end(&mut text).context("unpacking the embedded oatkDB")?;
    fs::create_dir_all(dest.parent().unwrap())?;
    let tmp = dest.with_file_name(format!(".{name}.{}", std::process::id()));
    fs::create_dir_all(&tmp)?;
    fs::write(tmp.join(fam.file_name().unwrap()), &text)?;
    if fs::rename(&tmp, &dest).is_err() {
        // another run got there first, or the directory exists without the .fam
        if !fam.exists() {
            fs::rename(tmp.join(fam.file_name().unwrap()), &fam)?;
        }
        let _ = fs::remove_dir_all(&tmp);
    }
    Ok(fam)
}

/// The reference tree as the port reads it (data/pipeline/: the Python poa's pipeline/ reference
/// files, at the same paths): $POA_PIPELINE_DIR if set (a poa checkout's data/pipeline), else
/// the embedded copy, unpacked once into the cache under a name of its own hash (whole or not at
/// all: into a temporary directory, then renamed).
pub fn pipeline_dir() -> Result<PathBuf> {
    if let Some(d) = std::env::var_os("POA_PIPELINE_DIR").filter(|d| !d.is_empty()) {
        return Ok(d.into());
    }
    let cache = cache_dir();
    let dest = cache.join(format!("pipeline-{PIPELINE_HASH}"));
    if dest.join(COMPLETE).exists() {
        return Ok(dest);
    }
    let mut raw = Vec::new();
    flate2::read::GzDecoder::new(PIPELINE_GZ).read_to_end(&mut raw).context("unpacking the embedded references")?;
    let tmp = cache.join(format!(".pipeline-{PIPELINE_HASH}.{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let mut at = 0usize;
    let mut take = |n: usize| -> Result<&[u8]> {
        let Some(b) = raw.get(at..at + n) else { bail!("the embedded references are truncated") };
        at += n;
        Ok(b)
    };
    loop {
        let Ok(len) = take(4) else { break };
        let len = u32::from_le_bytes(len.try_into()?) as usize;
        let rel = String::from_utf8(take(len)?.to_vec())?;
        let n = u64::from_le_bytes(take(8)?.try_into()?) as usize;
        let path = tmp.join(&rel);
        fs::create_dir_all(path.parent().unwrap())?;
        fs::write(&path, take(n)?).with_context(|| format!("writing {}", path.display()))?;
    }
    fs::write(tmp.join(COMPLETE), b"")?;
    if let Err(e) = fs::rename(&tmp, &dest) {
        if dest.join(COMPLETE).exists() {
            // another run unpacked it first
            let _ = fs::remove_dir_all(&tmp);
        } else if dest.exists() {
            // a run that stopped half way
            fs::remove_dir_all(&dest)?;
            fs::rename(&tmp, &dest)?;
        } else {
            return Err(e).with_context(|| format!("moving the references into {}", dest.display()));
        }
    }
    Ok(dest)
}
