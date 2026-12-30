//! The de novo gene calls (denovo_annotation/ of the Python poa): three scans of each assembly
//! (nhmmscan against oatkDB, tRNAscan-SE, nhmmer for rRNAs), one GFF per assembly from them,
//! and gene_calls.tsv. Each writes the files the Python stage writes, where it writes them.

pub mod combined;
pub mod gene_calls;
pub mod nhmmscan;
pub mod rrna;
pub mod trnascan;

use std::path::{Path, PathBuf};

/// analysis/denovo_annotation/work/<sub> under the data root.
pub fn work_dir(root: &Path, sub: &str) -> PathBuf {
    root.join("analysis/denovo_annotation/work").join(sub)
}

/// A file written whole or not at all (into a temporary file beside it, then renamed).
pub fn write_atomic(path: &Path, text: &[u8]) -> std::io::Result<()> {
    let tmp = path.with_extension(format!("{}.tmp", path.extension().map(|e| e.to_string_lossy()).unwrap_or_default()));
    std::fs::write(&tmp, text)?;
    std::fs::rename(&tmp, path)
}
