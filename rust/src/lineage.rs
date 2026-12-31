//! Which reference lineage a species' annotation uses: common/lineage.py of the Python poa (its
//! docstring has the why of each lineage and number).

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use crate::pyfmt;

pub const DEFAULT: &str = "angiosperm";
/// The lineages with references of their own, the default first (LINEAGES).
pub const LINEAGES: [&str; 3] = [DEFAULT, "moss", "liverwort"];
/// The lineages on top of the default references (BORROWS).
pub const BORROWS: [&str; 3] = ["fern", "horsetail", "lycophyte"];
/// The lineages looked for among the species left on the default references (DETECTED).
pub const DETECTED: [&str; 3] = ["fern", "horsetail", "lycophyte"];
/// For profiles that record their references' editing sites: a C-to-U edit at an edited column
/// and at any other.
pub const KNOWN_EDIT_PENALTY: f64 = 1.5;
pub const NOVEL_EDIT_PENALTY: f64 = 10.0;
const MIN_SHARED_GENES: usize = 4;
/// lineage.tsv's columns (COLUMNS).
pub const COLUMNS: [&str; 14] = [
    "species",
    "lineage",
    "decided_by",
    "n_genes",
    "moss_margin",
    "liverwort_margin",
    "fern_margin",
    "horsetail_margin",
    "lycophyte_margin",
    "edit_sites",
    "mito_site_calls",
    "mito_known_site_calls",
    "pltd_site_calls",
    "pltd_known_site_calls",
];

/// Whether `l` is a value of --lineage (CHOICES).
pub fn is_choice(l: &str) -> bool {
    l == "auto" || LINEAGES.contains(&l) || BORROWS.contains(&l)
}

/// The lineage whose templates and profiles `l` uses.
pub fn reference(l: &str) -> &str {
    if BORROWS.contains(&l) { DEFAULT } else { l }
}

/// The genes `l` ends at an edit-made stop (EDITED_STOP_GENES).
pub fn edited_stop_genes(l: &str) -> &'static [&'static str] {
    if l == "fern" { &["psbJ"] } else { &[] }
}

/// The cost of a stop read-through for `l` (STOP_EDIT_PENALTY).
pub fn stop_edit_penalty(l: &str) -> Option<f64> {
    matches!(l, "fern" | "lycophyte").then_some(2.5)
}

/// The cost of any other U-to-C edit for `l`'s mito genes on its own profiles.
pub fn reverse_edit_penalty(l: &str) -> Option<f64> {
    (l == "fern").then_some(5.0)
}

/// How far transsplice may slide an exon junction for `l`'s mito genes on its own templates
/// (JUNCTION_SLIDE).
pub fn junction_slide(l: &str) -> Option<i64> {
    (l == "fern").then_some(6)
}

/// The cost of a C-to-U edit for `l`'s genes on its own references (EDIT_PENALTY).
pub fn edit_penalty(l: &str) -> Option<f64> {
    (l == "moss").then_some(6.0)
}

fn min_margin(l: &str) -> Option<f64> {
    match l {
        "moss" => Some(215.0),
        "liverwort" => Some(275.0),
        "fern" => Some(60.0),
        "horsetail" | "lycophyte" => Some(250.0),
        _ => None,
    }
}

/// Bundled editing profiles of a lineage (`<dir>/<organelle>/<gene>.pssm`).
pub fn editing_profiles(pipeline: &Path, l: &str) -> PathBuf {
    pipeline.join("editing/reference/lineages").join(l)
}

/// trans_splicing/reference/ for the default lineage, reference/lineages/<l>/ otherwise.
pub fn trans_splicing_reference(pipeline: &Path, l: &str) -> PathBuf {
    let base = pipeline.join("trans_splicing/reference");
    if l == DEFAULT { base } else { base.join("lineages").join(l) }
}

/// One species' {lineage: {gene: orfedit score}}, in the order the lineages were run.
pub type Scores = Vec<(String, BTreeMap<String, f64>)>;
/// {lineage: (margin, genes compared)}, in that order.
pub type Margins = Vec<(String, (f64, usize))>;

/// lineage.margins: for each lineage but the default, the mean score advantage over the default
/// profiles of the genes scored both ways, and how many there are.
pub fn margins(scores: &Scores) -> Margins {
    let none = BTreeMap::new();
    let base = scores.iter().find(|(l, _)| l == DEFAULT).map_or(&none, |(_, g)| g);
    let mut out = Margins::new();
    for (name, genes) in scores {
        let shared: Vec<&String> = genes.keys().filter(|g| base.contains_key(*g)).collect();
        if name != DEFAULT && !shared.is_empty() {
            let sum = pyfmt::py_sum(shared.iter().map(|g| genes[*g] - base[*g]));
            out.push((name.clone(), (sum / shared.len() as f64, shared.len())));
        }
    }
    out
}

/// lineage.choose: the largest margin (the first of equal ones) among the lineages (of `among`)
/// that reach their minimum over enough genes, else the default lineage.
pub fn choose(margins: &Margins, among: &[&str]) -> String {
    let mut best: Option<(&str, f64)> = None;
    for (l, (m, n)) in margins {
        let ok = among.contains(&l.as_str()) && min_margin(l).is_some_and(|min| *n >= MIN_SHARED_GENES && *m >= min);
        if ok && best.is_none_or(|(_, b)| *m > b) {
            best = Some((l, *m));
        }
    }
    best.map_or(DEFAULT, |(l, _)| l).to_string()
}

/// lineage.follows_sites: whether a species edits where the default references do, from its
/// C-to-U calls at the ordinary cost ({organelle: (at known columns, all)}): on its mito calls if
/// there are enough, else its plastid ones, else not.
pub fn follows_sites(calls: &[(String, (usize, usize))]) -> bool {
    for (organelle, min_share, min_calls) in [("mito", 0.65, 20), ("pltd", 0.10, 10)] {
        let (known, n) = calls.iter().find(|(o, _)| o == organelle).map_or((0, 0), |(_, c)| *c);
        if n >= min_calls {
            return known as f64 / n as f64 >= min_share;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn choose_needs_margin_and_genes() {
        let m: Margins = vec![("moss".into(), (300.0, 4)), ("liverwort".into(), (300.0, 3))];
        assert_eq!(choose(&m, &LINEAGES), "moss");
        let m: Margins = vec![("moss".into(), (200.0, 10)), ("liverwort".into(), (280.0, 10))];
        assert_eq!(choose(&m, &LINEAGES), "liverwort");
        assert_eq!(choose(&m, &DETECTED), DEFAULT);
        let m: Margins = vec![("fern".into(), (260.0, 5)), ("horsetail".into(), (260.0, 5))];
        assert_eq!(choose(&m, &DETECTED), "fern");
    }

    #[test]
    fn margins_over_shared_genes() {
        let g = |v: &[(&str, f64)]| v.iter().map(|(k, x)| (k.to_string(), *x)).collect::<BTreeMap<_, _>>();
        let s: Scores = vec![
            (DEFAULT.into(), g(&[("atp1", 100.0), ("cox1", 200.0)])),
            ("moss".into(), g(&[("atp1", 400.0), ("nad1", 50.0)])),
        ];
        assert_eq!(margins(&s), vec![("moss".to_string(), (300.0, 1))]);
        assert!(follows_sites(&[("mito".into(), (13, 20))]));
        assert!(!follows_sites(&[("mito".into(), (12, 20))]));
        assert!(follows_sites(&[("mito".into(), (0, 19)), ("pltd".into(), (1, 10))]));
    }
}
