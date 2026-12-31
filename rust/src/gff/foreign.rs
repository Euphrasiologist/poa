//! Which organelle a gene call belongs to, for the genes both organelles have:
//! common/organelle_origin.py of the Python poa (its docstring has the evidence). A call's
//! protein is scored against the same gene's whole-protein profile in both organelles by a local
//! alignment; one scoring at least FOREIGN_MIN_RATIO times as well, and at least
//! FOREIGN_MIN_SCORE, against the other organelle's profile is that organelle's DNA.

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

const ORIGIN_GENES: [&str; 7] = ["rpl2", "rpl16", "rps3", "rps4", "rps12", "rps14", "rps19"];
const FOREIGN_MIN_RATIO: f64 = 2.0;
const FOREIGN_MIN_SCORE: f64 = 50.0;
/// Cost of a gap position in the local alignment (one residue or column left out).
const GAP: f64 = -4.0;

/// A profile: the score-matrix column of each residue byte, and the profile's columns (20
/// scores each).
pub struct Profile {
    index: [Option<usize>; 256],
    scores: Vec<Vec<f64>>,
}

/// Where `gene`'s whole-protein profile for `organelle` may be, first choice first.
fn profile_paths(pipe: &Path, organelle: &str, gene: &str) -> [PathBuf; 3] {
    let (ed, ts) = (pipe.join("editing/reference"), pipe.join("trans_splicing/reference"));
    if organelle == "mito" {
        [
            ed.join(format!("profiles_refseq/mito/{gene}.pssm")),
            ts.join(format!("profiles/{gene}/whole_gene.pssm")),
            ed.join(format!("profiles/mito/{gene}.pssm")),
        ]
    } else {
        [
            ed.join(format!("lineages/angiosperm/pltd/{gene}.pssm")),
            ts.join(format!("plastid/profiles/{gene}/whole_gene.pssm")),
            ed.join(format!("profiles/pltd/{gene}.pssm")),
        ]
    }
}

/// The first of the profiles there is (load_profile): its first row names the residues of the
/// first 20 columns, each further non-blank row is a profile column.
fn load_profile(pipe: &Path, organelle: &str, gene: &str) -> Option<Profile> {
    let path = profile_paths(pipe, organelle, gene).into_iter().find(|p| p.exists())?;
    let text = fs::read_to_string(&path).ok()?;
    let mut rows = text.lines().filter(|l| !l.trim().is_empty()).map(|l| l.split('\t').collect::<Vec<_>>());
    let header = rows.next()?;
    let mut index = [None; 256];
    for (i, a) in header.iter().take(20).enumerate() {
        if let [b] = a.as_bytes() {
            index[*b as usize] = Some(i);
        }
    }
    let scores = rows.map(|r| r.iter().take(20).map(|x| x.trim().parse::<f64>().unwrap_or(f64::NAN)).collect()).collect();
    Some(Profile { index, scores })
}

/// numpy's maximum of two numbers neither of them NaN.
fn maximum(a: f64, b: f64) -> f64 {
    if b > a { b } else { a }
}

/// local_score: the best local alignment score of `protein` (deleted columns `-` and stops left
/// out, case ignored) to the profile, linear gaps of GAP; the numpy computation step by step, so
/// that every sum rounds as there.
pub fn local_score(protein: &str, p: &Profile) -> f64 {
    let residues: Vec<usize> = protein.bytes().filter_map(|c| p.index[c.to_ascii_uppercase() as usize]).collect();
    let n = p.scores.len();
    let (mut row, mut here) = (vec![0.0f64; n + 1], vec![0.0f64; n + 1]);
    let mut best = 0.0f64;
    for a in residues {
        for j in 0..=n {
            let diag = if j == 0 { 0.0 } else { row[j - 1] + p.scores[j - 1][a] };
            here[j] = maximum(maximum(diag, row[j] + GAP), 0.0);
        }
        // a run of profile columns left out: row[j] = max over k <= j of here[k] + GAP * (j - k)
        let mut acc = f64::NEG_INFINITY;
        let mut top = f64::NEG_INFINITY;
        for j in 0..=n {
            let gj = GAP * j as f64;
            acc = maximum(acc, here[j] - gj);
            row[j] = maximum(acc + gj, 0.0);
            top = maximum(top, row[j]);
        }
        if top > best {
            best = top;
        }
    }
    best
}

/// call_key: what a call is known by: an edited copy (several can share a gene's name) by its
/// location too, `gene@contig:start-end`; a reconstructed gene by its name.
pub fn call_key(gene: &str, at: Option<(&str, i64, i64)>) -> String {
    match at {
        Some((contig, start, end)) => format!("{gene}@{contig}:{start}-{end}"),
        None => gene.to_string(),
    }
}

/// One call to test: species, organelle, gene (name as called), protein, and for an edited copy
/// its location (call_key).
pub struct Call<'a> {
    pub species: &'a str,
    pub organelle: &'a str,
    pub gene: &'a str,
    pub protein: &'a str,
    pub at: Option<(&'a str, i64, i64)>,
}

/// foreign_calls: (species, organelle, call_key) -> the other organelle ("pltd" or "mito") for
/// each call whose protein is that organelle's.
pub fn foreign_calls(pipe: &Path, calls: &[Call]) -> HashMap<(String, String, String), &'static str> {
    let mut profiles: HashMap<(&'static str, String), Option<Profile>> = HashMap::new();
    let mut out = HashMap::new();
    for c in calls {
        let name = c.gene.split('|').next().unwrap_or("");
        if !ORIGIN_GENES.contains(&name) || !matches!(c.organelle, "mito" | "pltd") {
            continue;
        }
        let (own, other): (&'static str, &'static str) = if c.organelle == "mito" { ("mito", "pltd") } else { ("pltd", "mito") };
        for o in [own, other] {
            profiles.entry((o, name.to_string())).or_insert_with(|| load_profile(pipe, o, name));
        }
        let (Some(own_p), Some(other_p)) = (&profiles[&(own, name.to_string())], &profiles[&(other, name.to_string())]) else {
            continue;
        };
        let (own_s, there) = (local_score(c.protein, own_p), local_score(c.protein, other_p));
        if there >= FOREIGN_MIN_SCORE && there >= FOREIGN_MIN_RATIO * own_s {
            out.insert((c.species.to_string(), c.organelle.to_string(), call_key(c.gene, c.at)), other);
        }
    }
    out
}
