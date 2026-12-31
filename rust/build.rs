//! Packs the reference data the port reads at run time, from the Python poa's src/poa/pipeline/,
//! into one gzipped archive in OUT_DIR, which src/data.rs embeds, with a hash of it that names the
//! directory it is unpacked into. Each file: its path under pipeline/ (u32 length, bytes), then its
//! contents (u64 length, bytes).

use std::io::Write;
use std::path::{Path, PathBuf};
use std::{env, fs};

/// (directory under src/poa/pipeline, whether a file under it, by its path there, is packed)
const PARTS: &[(&str, fn(&str) -> bool)] = &[
    // editing profiles of every lineage; the DToL frameshift table
    ("editing/reference", |p| p.ends_with(".pssm") || p.ends_with(".tsv")),
    // exon templates (<...>/profiles/<gene>/: exonN.pssm/.threshold/.frame, whole_gene.pssm,
    // junctions.tsv, introns.tsv) of every lineage and of the plastid
    // the QC table's core genes and assembly sizes
    ("qc_basic_stats/reference", |p| p.ends_with(".tsv")),
    ("trans_splicing/reference", |p| {
        p.contains("/profiles/") && [".pssm", ".threshold", ".frame", ".tsv"].iter().any(|e| p.ends_with(e))
    }),
];

fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(entries) = fs::read_dir(dir) else { return };
    for e in entries.flatten() {
        let p = e.path();
        if p.is_dir() {
            walk(&p, out);
        } else {
            out.push(p);
        }
    }
}

fn main() {
    let pipeline = Path::new(&env::var("CARGO_MANIFEST_DIR").unwrap()).join("../src/poa/pipeline");
    println!("cargo:rerun-if-changed=build.rs");
    let mut files = Vec::new();
    for (dir, wanted) in PARTS {
        let root = pipeline.join(dir);
        println!("cargo:rerun-if-changed={}", root.display());
        let mut found = Vec::new();
        walk(&root, &mut found);
        for p in found {
            let rel = p.strip_prefix(&pipeline).unwrap().to_string_lossy().replace('\\', "/");
            if wanted(&rel) {
                files.push((rel, p));
            }
        }
    }
    files.sort();
    let mut raw = Vec::new();
    for (rel, p) in &files {
        println!("cargo:rerun-if-changed={}", p.display());
        let data = fs::read(p).unwrap();
        raw.extend((rel.len() as u32).to_le_bytes());
        raw.extend(rel.as_bytes());
        raw.extend((data.len() as u64).to_le_bytes());
        raw.extend(&data);
    }
    // FNV-1a
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in &raw {
        h ^= u64::from(*b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    let out = PathBuf::from(env::var("OUT_DIR").unwrap());
    let file = fs::File::create(out.join("pipeline.bin.gz")).unwrap();
    let mut gz = flate2::write::GzEncoder::new(file, flate2::Compression::best());
    gz.write_all(&raw).unwrap();
    gz.finish().unwrap();
    fs::write(out.join("pipeline.hash"), format!("{h:016x}")).unwrap();
}
