//! poa: the plant organelle annotator. `poa run` annotates one sample's mitochondrial and/or
//! plastid assembly: gene calls, RNA-editing-aware ORFs, spliced genes, GFF3 and a QC table.
//!
//! This is the Rust port of the Python poa's `poa run`, and its target is the Python poa's output,
//! byte for byte (dev/rustport/ has the golden harness). Each module ports one part of the Python
//! pipeline and says which.

pub mod check;

pub mod data;
pub mod dataset;
pub mod denovo;
pub mod editing;
pub mod frame;
pub mod gff;
pub mod lineage;
pub mod origin;
pub mod low_depth;
pub mod pyfmt;
pub mod sample_qc;
pub mod species;
pub mod run;
pub mod splicing;
pub mod transfers;
pub mod tsv;
pub mod unitig_coords;
