//! The reference data poa embeds, and where it is unpacked: common/oatkdb.py and
//! denovo_annotation/rrna_nhmmer.py of the Python poa.

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};

/// oatkDB's gene-family databases (see src/poa/data/oatkdb/NOTICE).
const MITO_FAM: (&str, &[u8]) = (
    "viridiplantae_mito_v20250217",
    include_bytes!("../../src/poa/data/oatkdb/viridiplantae_mito_v20250217.fam.gz"),
);
const PLTD_FAM: (&str, &[u8]) = (
    "viridiplantae_pltd_v20260928",
    include_bytes!("../../src/poa/data/oatkdb/viridiplantae_pltd_v20260928.fam.gz"),
);
/// barrnap's bacterial 16S/23S/5S models and Rfam's RF00001 (see src/poa/data/rrna/NOTICE).
pub const PLANT_HMM: &[u8] = include_bytes!("../../src/poa/data/rrna/plant.hmm");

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
