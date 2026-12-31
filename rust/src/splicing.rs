//! Spliced genes: trans_splicing/reconstruct.py of the Python poa (its docstrings have the why of
//! each step). transsplice, as a library in this process, reconstructs each species' spliced
//! genes from every gene call of theirs: the trans- and cis-spliced mito genes on the exon
//! templates of the species' lineage (editing's lineage.tsv), and the plastid genes with introns
//! on the plastid templates. Species are run in batches, one per set of options (a lineage's own
//! edit costs, the editing-site costs), as the Python poa ran one `transsplice scan-batch` per
//! set; a eudicot mito rpl2 with a frame change in its last exon is reconstructed again in one
//! reading frame (TRUNCATED_FORMS). The tables are built as pandas builds them (crate::frame).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use orfedit::ScanParams;
use orfedit::fasta::FastaIndex;
use rayon::prelude::*;
use transsplice::candidate::RawFragment;
use transsplice::template::GeneTemplate;
use transsplice::{Circular, DenovoScan, DenovoTask, Prepared};

use crate::editing::manifest::{self, GeneCall};
use crate::editing::{self, orfedit::PLASTID_STOP_EDIT_END_MARGIN};
use crate::frame::Frame;
use crate::{data, lineage as lin, pyfmt, species};

const ORGANELLES: [&str; 2] = ["mito", "pltd"];
const MERGE_DISTANCE: i64 = 5000;
const JUNCTION_DISTANCE_THRESHOLD: i64 = 10000;
const EXON_FLANK: i64 = 60;
/// transsplice's cost of a frame change inside a gene (as editing's orfedit)
const FRAMESHIFT_PENALTY: f64 = 20.0;
/// transsplice's cost of a junction that comes out trans, times the share of the template's
/// references in which it is cis
const TRANS_JUNCTION_PENALTY: f64 = 60.0;
/// scan.DEFAULT_INTERNAL_STOP_PENALTY: a stop inside a gene is aligned at a cost and shown
const INTERNAL_STOP_PENALTY: f64 = 20.0;
/// transsplice's --edit-penalty default
const EDIT_PENALTY: f64 = 2.5;

const TRANS_SPLICED_MITO: [&str; 4] = ["nad1", "nad2", "nad5", "rps3"];
pub(crate) const CIS_SPLICED_MITO: [&str; 6] = ["nad4", "nad7", "ccmFc", "cox2", "rpl2", "rps10"];
/// Plastid genes whose first exon is a few codons: single-exon genes on a lineage's editing
/// profiles when its own plastid templates lack them.
const PLASTID_SHORT_FIRST_EXON: [&str; 3] = ["petB", "petD", "rpl16"];
pub(crate) const PLASTID_SPLICED: [&str; 12] =
    ["atpF", "clpP", "ndhA", "ndhB", "rpl2", "rpoC1", "rps12", "rps16", "ycf3", "petB", "petD", "rpl16"];
/// The lineages LINEAGE_EXTRA_SPLICED names (for mito_spliced(None)).
const EXTRA_SPLICED_LINEAGES: [&str; 4] = ["liverwort", "fern", "horsetail", "lycophyte"];

/// TRUNCATED_FORMS: (organelle, gene) -> (its exon, the most bp the short form gives it).
fn truncated_form(organelle: &str, gene: &str) -> Option<(&'static str, i64)> {
    (organelle == "mito" && gene == "rpl2").then_some(("2", 200))
}

const OUT_NAMES: [&str; 5] =
    ["reconstructed_genes", "reconstructed_exons", "reconstructed_junctions", "reconstructed_edits", "reconstructed_frameshifts"];
const GENE_COLUMNS: [&str; 10] = [
    "species", "organelle", "gene", "n_slots", "n_filled", "complete", "whole_gene_score", "whole_gene_n_edits", "protein",
    "n_internal_stops",
];
const EXON_COLUMNS: [&str; 13] = [
    "species", "organelle", "gene", "slot", "contig", "start", "end", "strand", "score", "n_edits", "via_denovo", "provenance",
    "phase",
];
const JUNCTION_COLUMNS: [&str; 7] = ["species", "organelle", "gene", "from_slot", "to_slot", "kind", "gap_bp"];
const EDIT_COLUMNS: [&str; 8] = ["species", "organelle", "gene", "slot", "genomic_pos", "profile_column", "resulting_aa", "edit"];
const FRAMESHIFT_COLUMNS: [&str; 12] = [
    "species", "organelle", "gene", "slot", "contig", "start", "end", "n_bases", "profile_column", "window_start", "window_end",
    "near_end",
];

type Tables = [Frame; 5];

fn empty_tables() -> Tables {
    [
        Frame::new(&GENE_COLUMNS),
        Frame::new(&EXON_COLUMNS),
        Frame::new(&JUNCTION_COLUMNS),
        Frame::new(&EDIT_COLUMNS),
        Frame::new(&FRAMESHIFT_COLUMNS),
    ]
}

/// reference_genes.mito_spliced: the mito genes reconstructed for `lineage`; with None, for any.
pub(crate) fn mito_spliced(lineage: Option<&str>) -> Vec<&'static str> {
    let genes: Vec<&'static str> = TRANS_SPLICED_MITO.iter().chain(&CIS_SPLICED_MITO).copied().collect();
    let extra: Vec<&'static str> = match lineage {
        None => EXTRA_SPLICED_LINEAGES
            .iter()
            .flat_map(|l| editing::lineage_extra_spliced(l).iter().copied())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect(),
        Some(l) => editing::lineage_extra_spliced(l).to_vec(),
    };
    // LINEAGE_NOT_RECONSTRUCTED
    let left_out: &[&str] = if lineage == Some("liverwort") { &["nad7"] } else { &[] };
    genes
        .iter()
        .copied()
        .chain(extra.into_iter().filter(|g| !genes.contains(g)))
        .filter(|g| !left_out.contains(g))
        .collect()
}

/// reference_genes.reference_dir for the plastid: the lineage's own plastid references
/// (LINEAGE_PLASTID), else the one set for every plastid.
fn plastid_reference(pipe: &Path, lineage: Option<&str>) -> PathBuf {
    match lineage {
        Some(l) if editing::LINEAGE_PLASTID.contains(&l) => lin::trans_splicing_reference(pipe, l).join("plastid"),
        _ => pipe.join("trans_splicing/reference/plastid"),
    }
}

/// The lineage whose exon templates each lineage uses (template_lineage): its own if it has any
/// (fern has, though it borrows the angiosperm editing profiles), else those of the lineage it
/// borrows from.
struct TemplateLineages(HashMap<String, String>);

impl TemplateLineages {
    fn new(pipe: &Path) -> TemplateLineages {
        let mut m = HashMap::new();
        for name in lin::LINEAGES.iter().chain(&lin::BORROWS) {
            let own = lin::trans_splicing_reference(pipe, name).join("profiles");
            let any = fs::read_dir(&own).is_ok_and(|rd| rd.flatten().any(|e| e.path().join("whole_gene.pssm").exists()));
            m.insert(name.to_string(), if any { name.to_string() } else { lin::reference(name).to_string() });
        }
        TemplateLineages(m)
    }

    fn of<'a>(&'a self, name: &'a str) -> &'a str {
        self.0.get(name).map_or_else(|| lin::reference(name), String::as_str)
    }
}

/// A manifest row: one gene call, a candidate exon fragment of a spliced gene.
#[derive(Clone, Debug)]
struct Row {
    species: String,
    organelle: String,
    gene: String,
    fasta: String,
    template_dir: String,
    contig: String,
    start: i64,
    end: i64,
    strand: String,
}

/// on_lineage_plastid_templates: is this plastid row on `lineage`'s own plastid templates?
fn on_lineage_plastid_templates(pipe: &Path, row: &Row, lineage: &str) -> bool {
    editing::LINEAGE_PLASTID.contains(&lineage)
        && Path::new(&row.template_dir).parent() == Some(plastid_reference(pipe, Some(lineage)).join("profiles").as_path())
}

/// {gene: template dir} for the `genes` with a template (whole_gene.pssm) in `dir`.
fn templates_in(dir: &Path, genes: &[&str]) -> BTreeMap<String, PathBuf> {
    genes.iter().filter(|g| dir.join(g).join("whole_gene.pssm").exists()).map(|g| (g.to_string(), dir.join(g))).collect()
}

/// build_manifest: every gene call of a spliced gene that the species' lineage has a template
/// for, in gene_calls order, mito first.
fn build_manifest(
    root: &Path,
    pipe: &Path,
    calls: &[GeneCall],
    lineage_of: &HashMap<String, String>,
    default_lineage: &str,
    organelles: &[&str],
    tl: &TemplateLineages,
) -> Result<Vec<Row>> {
    // every lineage with reference genomes, with its own spliced genes (fern atp1, cox1, rps14)
    let mut templates: HashMap<&str, BTreeMap<String, PathBuf>> = HashMap::new();
    for name in lin::LINEAGES.iter().chain(&lin::BORROWS) {
        let dir = lin::trans_splicing_reference(pipe, name).join("profiles");
        templates.insert(name, templates_in(&dir, &mito_spliced(Some(name))));
    }
    let plastid = templates_in(&plastid_reference(pipe, None).join("profiles"), &PLASTID_SPLICED);
    let plastid_own: HashMap<&str, BTreeMap<String, PathBuf>> = editing::LINEAGE_PLASTID
        .iter()
        .map(|l| (*l, templates_in(&plastid_reference(pipe, Some(l)).join("profiles"), &PLASTID_SPLICED)))
        .collect();
    let mut missing: BTreeSet<String> = TRANS_SPLICED_MITO
        .iter()
        .chain(&CIS_SPLICED_MITO)
        .filter(|g| !templates[lin::DEFAULT].contains_key(**g))
        .map(|g| g.to_string())
        .collect();
    if organelles.contains(&"pltd") {
        missing.extend(PLASTID_SPLICED.iter().filter(|g| !plastid.contains_key(**g)).map(|g| format!("pltd {g}")));
    }
    if !missing.is_empty() {
        eprintln!("[warn] reconstruct: no template for {missing:?}");
    }
    let plastid_template = |lineage: &str, gene: &str| -> Option<PathBuf> {
        if let Some(p) = plastid_own.get(lineage).and_then(|m| m.get(gene)) {
            return Some(p.clone());
        }
        if PLASTID_SHORT_FIRST_EXON.contains(&gene) && editing::LINEAGE_PLASTID.contains(&lineage) {
            return None;
        }
        plastid.get(gene).cloned()
    };

    let mut rows = Vec::new();
    for &organelle in organelles {
        let genes: Vec<&str> = if organelle == "pltd" { PLASTID_SPLICED.to_vec() } else { mito_spliced(None) };
        let data_root = root.join("data").join(species::data_dir(organelle));
        if !data_root.is_dir() {
            continue;
        }
        let mut fasta_of: HashMap<&str, Option<String>> = HashMap::new();
        for c in calls.iter().filter(|c| c.organelle == organelle && genes.contains(&c.gene.as_str())) {
            let lineage = lineage_of.get(&c.species).map_or(default_lineage, String::as_str);
            let template = if organelle == "pltd" {
                plastid_template(lineage, &c.gene)
            } else {
                templates.get(tl.of(lineage)).and_then(|t| t.get(&c.gene)).cloned()
            };
            let Some(template) = template else { continue };
            if !fasta_of.contains_key(c.species.as_str()) {
                let a = species::resolve_species(&data_root.join(&c.species), organelle)?;
                fasta_of.insert(&c.species, a.map(|a| a.ctg_fasta.to_string_lossy().into_owned()));
            }
            let Some(fasta) = fasta_of[c.species.as_str()].clone() else { continue };
            rows.push(Row {
                species: c.species.clone(),
                organelle: organelle.to_string(),
                gene: c.gene.clone(),
                fasta,
                template_dir: template.to_string_lossy().into_owned(),
                contig: c.contig.clone(),
                start: c.start,
                end: c.end,
                strand: c.strand.clone(),
            });
        }
    }
    Ok(rows)
}

fn write_manifest(rows: &[&Row], path: &Path) -> Result<()> {
    let mut s = String::from("species\torganelle\tgene\tfasta\ttemplate_dir\tcontig\tstart\tend\tstrand\n");
    for r in rows {
        s += &format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.species, r.organelle, r.gene, r.fasta, r.template_dir, r.contig, r.start, r.end, r.strand
        );
    }
    fs::write(path, s).with_context(|| format!("writing {}", path.display()))
}

/// The options of one batch: the stop read-through cost, the other U-to-C edit cost, the
/// junction slide, the C-to-U edit cost, the editing-site costs, the stop end margin (each
/// None for transsplice's default).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Key {
    stop: Option<f64>,
    reverse: Option<f64>,
    slide: Option<i64>,
    edit: Option<f64>,
    sites: bool,
    stop_margin: Option<usize>,
}

impl Key {
    /// reconstruct()'s sort key: `tuple((v is not None, v or 0) for v in key)`.
    fn order(&self) -> [(bool, f64); 6] {
        let o = |v: Option<f64>| (v.is_some(), v.unwrap_or(0.0));
        [
            o(self.stop),
            o(self.reverse),
            o(self.slide.map(|x| x as f64)),
            o(self.edit),
            (true, if self.sites { 1.0 } else { 0.0 }),
            o(self.stop_margin.map(|x| x as f64)),
        ]
    }

    fn describe(&self, in_frame: bool) -> String {
        let mut s = String::new();
        if let Some(v) = self.stop {
            s += &format!(" (stop read-through at {})", pyfmt::repr(v));
        }
        if let Some(v) = self.reverse {
            s += &format!(" (other U-to-C edits at {})", pyfmt::repr(v));
        }
        if let Some(v) = self.slide {
            s += &format!(" (junction slide {v})");
        }
        if let Some(v) = self.edit {
            s += &format!(" (C-to-U edits at {})", pyfmt::repr(v));
        }
        if self.sites {
            s += &format!(
                " (editing sites: {} at a known column, {} elsewhere)",
                pyfmt::repr(lin::KNOWN_EDIT_PENALTY),
                pyfmt::repr(lin::NOVEL_EDIT_PENALTY)
            );
        }
        if let Some(v) = self.stop_margin {
            s += &format!(" (no stop read through in the last {v} columns)");
        }
        if in_frame {
            s += " (in one reading frame)";
        }
        s
    }

    /// transsplice's settings for this batch (`in_frame`: no frame change, no stop read through).
    fn params(&self, in_frame: bool) -> ScanParams {
        ScanParams {
            gap_open: 8.0,
            gap_extend: 1.0,
            edit_penalty: self.edit.unwrap_or(EDIT_PENALTY),
            reverse_edit_penalty: self.reverse.unwrap_or(f64::INFINITY),
            stop_edit_penalty: self.stop.unwrap_or(f64::INFINITY),
            stop_edit_end_margin: self.stop_margin.unwrap_or(0),
            known_edit_penalty: self.sites.then_some(lin::KNOWN_EDIT_PENALTY),
            novel_edit_penalty: self.sites.then_some(lin::NOVEL_EDIT_PENALTY),
            internal_stop_penalty: if in_frame { f64::INFINITY } else { INTERNAL_STOP_PENALTY },
            end_margin: 0,
            flank: 0,
            frameshift_penalty: if in_frame { f64::INFINITY } else { FRAMESHIFT_PENALTY },
            ..ScanParams::default()
        }
    }
}

/// transsplice scan-batch, in this process: FASTAs (round their origin where circular) and
/// templates loaded once for the whole stage.
#[derive(Default)]
struct TransSplice {
    fastas: HashMap<String, Option<(FastaIndex, Circular)>>,
    templates: HashMap<String, Option<GeneTemplate>>,
}

/// One gene's rows of the five tables, as text cells.
type GeneRows = (Vec<String>, Vec<Vec<String>>, Vec<Vec<String>>, Vec<Vec<String>>, Vec<Vec<String>>);

impl TransSplice {
    fn load(&mut self, fasta: &str, template_dir: &str, gene: &str) {
        self.templates.entry(template_dir.to_string()).or_insert_with(|| match GeneTemplate::load(Path::new(template_dir), gene) {
            Ok(t) => Some(t),
            Err(e) => {
                eprintln!("[warn] transsplice: failed to load template {template_dir}: {e:#}");
                None
            }
        });
        self.fastas.entry(fasta.to_string()).or_insert_with(|| match FastaIndex::load(Path::new(fasta)) {
            Ok(mut idx) => {
                // a circular contig's sequence goes on round its origin
                let names = transsplice::circular_contigs(Path::new(fasta)).unwrap_or_default();
                let circular = transsplice::wrap_circular(&mut idx, &names);
                Some((idx, circular))
            }
            Err(e) => {
                eprintln!("[warn] transsplice: failed to load fasta {fasta}: {e:#}");
                None
            }
        });
    }

    /// The five tables of a scan-batch over `rows`, as `pd.read_csv(dtype=str)` reads them; the
    /// frameshifts only when `frameshifts`, else none (as reconstruct() writes them then).
    fn scan_batch(&mut self, rows: &[&Row], params: &ScanParams, slide: i64, frameshifts: bool) -> Result<Tables> {
        transsplice::set_junction_slide(slide);
        transsplice::set_trans_junction_penalty(TRANS_JUNCTION_PENALTY);
        eprintln!("[info] transsplice: {} manifest rows", rows.len());
        // (species, organelle, gene, fasta, template_dir), sorted: the output row order
        type GroupKey = (String, String, String, String, String);
        let mut groups: BTreeMap<GroupKey, Vec<&Row>> = BTreeMap::new();
        for r in rows {
            if r.strand.is_empty() {
                bail!("transsplice: empty strand ({} {} {})", r.species, r.gene, r.contig);
            }
            let k = (r.species.clone(), r.organelle.clone(), r.gene.clone(), r.fasta.clone(), r.template_dir.clone());
            groups.entry(k).or_default().push(r);
        }
        for k in groups.keys() {
            self.load(&k.3, &k.4, &k.2);
        }
        let group_vec: Vec<(&GroupKey, &Vec<&Row>)> = groups.iter().collect();
        let (templates, fastas) = (&self.templates, &self.fastas);
        let template = |k: &GroupKey| templates.get(&k.4).and_then(Option::as_ref);
        let fasta = |k: &GroupKey| fastas.get(&k.3).and_then(Option::as_ref);

        // Three stages, each a flat pool of parallel tasks, as transsplice's scan-batch: score
        // and assign every gene's candidates; run every de novo scan, largest first; finish
        // every gene.
        let prepared: Vec<Option<(Prepared, Vec<DenovoTask>)>> = group_vec
            .par_iter()
            .with_max_len(1)
            .map(|(key, frags)| {
                let t = template(key)?;
                let (idx, circular) = fasta(key)?;
                let fragments: Vec<RawFragment> = frags
                    .iter()
                    .map(|f| RawFragment {
                        contig: f.contig.clone(),
                        start: f.start,
                        end: f.end,
                        strand: f.strand.chars().next().unwrap_or('+'),
                    })
                    .collect();
                Some(transsplice::prepare_gene(idx, &fragments, t, params, MERGE_DISTANCE, EXON_FLANK, circular))
            })
            .collect();
        let (prepared, tasks): (Vec<Option<Prepared>>, Vec<Vec<DenovoTask>>) = prepared
            .into_iter()
            .map(|p| match p {
                Some((p, t)) => (Some(p), t),
                None => (None, Vec::new()),
            })
            .unzip();
        let mut jobs: Vec<(u64, usize, usize)> = Vec::new(); // (cells, gene, task)
        for (gi, gene_tasks) in tasks.iter().enumerate() {
            let Some(t) = template(group_vec[gi].0) else { continue };
            for (ti, task) in gene_tasks.iter().enumerate() {
                jobs.push((task.cells(t), gi, ti));
            }
        }
        jobs.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        let scanned: Vec<(usize, usize, DenovoScan)> = jobs
            .par_iter()
            .with_max_len(1)
            .map(|&(_, gi, ti)| {
                let key = group_vec[gi].0;
                let (idx, _) = fasta(key).expect("a task's FASTA is loaded");
                let t = template(key).expect("a task's template is loaded");
                (gi, ti, transsplice::denovo_scan(idx, t, params, &tasks[gi][ti]))
            })
            .collect();
        let mut scans: Vec<Vec<DenovoScan>> = tasks.iter().map(|t| vec![None; t.len()]).collect();
        for (gi, ti, scan) in scanned {
            scans[gi][ti] = scan;
        }
        let work: Vec<(&GroupKey, Prepared, Vec<DenovoTask>, Vec<DenovoScan>)> = group_vec
            .iter()
            .zip(prepared)
            .zip(tasks)
            .zip(scans)
            .filter_map(|((((key, _), prepared), tasks), scans)| Some((*key, prepared?, tasks, scans)))
            .collect();
        let results: Vec<GeneRows> = work
            .into_par_iter()
            .with_max_len(1)
            .filter_map(|(key, prepared, tasks, scans)| {
                let t = template(key)?;
                let (idx, circular) = fasta(key)?;
                let id = || vec![key.0.clone(), key.1.clone(), key.2.clone()];
                let row = |rest: Vec<String>| -> Vec<String> { id().into_iter().chain(rest).collect() };
                match transsplice::finish_gene(idx, prepared, &tasks, &scans, t, params, JUNCTION_DISTANCE_THRESHOLD, EXON_FLANK, circular) {
                    Ok(o) => {
                        let n_stops = o.protein.bytes().filter(|&b| b == b'*').count();
                        let gene = row(vec![
                            o.n_slots.to_string(),
                            o.n_filled.to_string(),
                            o.complete.to_string(),
                            format!("{:.3}", o.whole_gene_score),
                            o.whole_gene_n_edits.to_string(),
                            o.protein.clone(),
                            n_stops.to_string(),
                        ]);
                        let exons = o
                            .exons
                            .iter()
                            .map(|e| {
                                row(vec![
                                    e.slot.to_string(),
                                    e.contig.clone(),
                                    e.start.to_string(),
                                    e.end.to_string(),
                                    e.strand.to_string(),
                                    format!("{:.3}", e.score),
                                    e.edits.len().to_string(),
                                    e.via_denovo.to_string(),
                                    e.provenance.clone(),
                                    e.phase.to_string(),
                                ])
                            })
                            .collect();
                        let junctions = o
                            .junctions
                            .iter()
                            .map(|j| row(vec![j.from_slot.to_string(), j.to_slot.to_string(), j.kind.to_string(), j.gap_bp.to_string()]))
                            .collect();
                        let edits = o
                            .exons
                            .iter()
                            .flat_map(|e| {
                                e.edits.iter().map(move |ed| {
                                    (e.slot, ed.genomic_pos, ed.profile_column, ed.resulting_aa, if ed.reverse { "U>C" } else { "C>U" })
                                })
                            })
                            .map(|(slot, pos, col, aa, kind)| {
                                row(vec![slot.to_string(), pos.to_string(), col.to_string(), aa.to_string(), kind.to_string()])
                            })
                            .collect();
                        let shifts = o
                            .frameshifts
                            .iter()
                            .map(|f| {
                                row(vec![
                                    f.slot.to_string(),
                                    f.contig.clone(),
                                    f.start.to_string(),
                                    f.end.to_string(),
                                    f.n_bases.to_string(),
                                    f.profile_column.to_string(),
                                    f.window_start.to_string(),
                                    f.window_end.to_string(),
                                    f.near_end.to_string(),
                                ])
                            })
                            .collect();
                        Some((gene, exons, junctions, edits, shifts))
                    }
                    Err(e) => {
                        eprintln!("[warn] transsplice: {} {} {}: {:#}", key.0, key.1, key.2, e);
                        None
                    }
                }
            })
            .collect();

        let mut t = empty_tables();
        let (mut n_complete, mut n_shifted) = (0, 0);
        for (gene, exons, junctions, edits, shifts) in results {
            n_complete += usize::from(gene[5] == "true");
            n_shifted += usize::from(!shifts.is_empty());
            t[0].push_text(gene);
            exons.into_iter().for_each(|r| t[1].push_text(r));
            junctions.into_iter().for_each(|r| t[2].push_text(r));
            edits.into_iter().for_each(|r| t[3].push_text(r));
            if frameshifts {
                shifts.into_iter().for_each(|r| t[4].push_text(r));
            }
        }
        eprintln!("[info] transsplice: {} genes reconstructed, {n_complete} complete, {n_shifted} with frameshifts", t[0].len());
        Ok(t)
    }
}

/// Columns `pd.read_csv` reads as booleans (every cell there one of its true or false words),
/// as Python writes them back.
fn read_csv_booleans(t: &mut Frame) {
    let word = |v: &str| match v {
        "True" | "TRUE" | "true" => Some("True"),
        "False" | "FALSE" | "false" => Some("False"),
        _ => None,
    };
    for c in 0..t.cols.len() {
        let present: Vec<&str> = t.rows.iter().filter_map(|r| r[c].as_deref()).collect();
        if !present.is_empty() && present.iter().all(|v| word(v).is_some()) {
            for r in &mut t.rows {
                if let Some(v) = r[c].as_deref().and_then(word) {
                    r[c] = Some(v.to_string());
                }
            }
        }
    }
}

/// (species, organelle, gene) of row `r`, if none is missing.
fn gene_key(t: &Frame, r: usize) -> Option<(String, String, String)> {
    Some((t.get(r, "species")?.to_string(), t.get(r, "organelle")?.to_string(), t.get(r, "gene")?.to_string()))
}

/// lineage.tsv's {species: lineage} (None without one) and the species it marks as corrected
/// at the editing-site costs (lin.load, lin.load_site_species).
fn load_lineages(analysis: &Path) -> Result<(Option<HashMap<String, String>>, HashSet<String>)> {
    let path = analysis.join("editing/results/lineage.tsv");
    if !path.exists() {
        return Ok((None, HashSet::new()));
    }
    let text = fs::read_to_string(&path).with_context(|| format!("reading {}", path.display()))?;
    let mut lines = text.lines();
    let cols: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let at = |c: &str| cols.iter().position(|x| *x == c);
    let (sp, l, sites) = (at("species"), at("lineage"), at("edit_sites"));
    let (mut of, mut site_species) = (HashMap::new(), HashSet::new());
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        let field = |k: Option<usize>| k.and_then(|k| f.get(k)).copied().unwrap_or("");
        of.insert(field(sp).to_string(), field(l).to_string());
        if field(sites) == "yes" {
            site_species.insert(field(sp).to_string());
        }
    }
    Ok((Some(of), site_species))
}

/// `poa stage trans-splicing`: reconstruct.reconstruct(root, gene_calls=..., lineage=...,
/// organelles=...) for every species (`poa run` never scopes it to some).
pub fn run(root: &Path, organelles: &[String], gene_calls: Option<&Path>, lineage: &str) -> Result<()> {
    if let Some(o) = organelles.iter().find(|o| !ORGANELLES.contains(&o.as_str())) {
        bail!("unknown organelle {o:?}; expected one of {ORGANELLES:?}");
    }
    if !lin::is_choice(lineage) {
        bail!("unknown lineage {lineage:?}; expected auto, {}, {}", lin::LINEAGES.join(", "), lin::BORROWS.join(", "));
    }
    let organelles: Vec<&str> = organelles.iter().map(String::as_str).collect();
    let analysis = root.join("analysis");
    let calls_path = gene_calls.map_or_else(|| analysis.join("denovo_annotation/results/gene_calls.tsv"), Path::to_path_buf);
    if !calls_path.exists() {
        bail!("missing {} - run the gene_calls stage first (or pass --gene-calls)", calls_path.display());
    }
    let calls = manifest::read_gene_calls(&calls_path)?;
    let (table, site_species) = load_lineages(&analysis)?;
    let lineage_of = if lineage == "auto" {
        table.unwrap_or_else(|| {
            eprintln!(
                "[warn] reconstruct: no {} (run the editing stage first) - using {} templates for every species",
                analysis.join("editing/results/lineage.tsv").display(),
                lin::DEFAULT
            );
            HashMap::new()
        })
    } else {
        HashMap::new()
    };
    let default_lineage = if lineage == "auto" { lin::DEFAULT } else { lineage };
    let lineage_for = |sp: &str| lineage_of.get(sp).map_or(default_lineage, String::as_str);
    let pipe = data::pipeline_dir()?;
    let tl = TemplateLineages::new(&pipe);

    let rows = build_manifest(root, &pipe, &calls, &lineage_of, default_lineage, &organelles, &tl)?;
    if rows.is_empty() {
        bail!("empty manifest - nothing to reconstruct");
    }
    let work_dir = analysis.join("trans_splicing/work");
    let results_dir = analysis.join("trans_splicing/results");
    fs::create_dir_all(&work_dir)?;
    fs::create_dir_all(&results_dir)?;

    // One batch per set of options, in first-appearance order, then sorted by them.
    let mut groups: Vec<(Key, Vec<&Row>)> = Vec::new();
    for row in &rows {
        let name = lineage_for(&row.species);
        let mito = row.organelle == "mito";
        let own = mito && tl.of(name) == name;
        let stop = lin::stop_edit_penalty(name);
        let on_own = if mito { tl.of(name) == name } else { on_lineage_plastid_templates(&pipe, row, name) };
        let key = Key {
            stop,
            reverse: if own { lin::reverse_edit_penalty(name) } else { None },
            slide: if own { lin::junction_slide(name) } else { None },
            edit: if on_own { lin::edit_penalty(name) } else { None },
            sites: site_species.contains(&row.species) && tl.of(name) == lin::DEFAULT,
            stop_margin: (stop.is_some() && row.organelle == "pltd").then_some(PLASTID_STOP_EDIT_END_MARGIN),
        };
        match groups.iter_mut().find(|(k, _)| *k == key) {
            Some((_, v)) => v.push(row),
            None => groups.push((key, vec![row])),
        }
    }
    groups.sort_by(|a, b| a.0.order().partial_cmp(&b.0.order()).expect("no NaN option"));

    let mut ts = TransSplice::default();
    let mut run_batch = |key: &Key, batch: &[&Row], tag: &str, in_frame: bool| -> Result<Tables> {
        let manifest_path = work_dir.join(format!("manifest{tag}.tsv"));
        write_manifest(batch, &manifest_path)?;
        eprintln!("[info] reconstruct: manifest has {} fragment rows -> {}{}", batch.len(), manifest_path.display(), key.describe(in_frame));
        ts.scan_batch(batch, &key.params(in_frame), key.slide.unwrap_or(0), !in_frame)
    };
    let mut parts: [Vec<Frame>; 5] = Default::default();
    for (n, (key, batch)) in groups.iter().enumerate() {
        let tag = if groups.len() == 1 { String::new() } else { format!(".{n}") };
        let out = run_batch(key, batch, &tag, false)?;
        for (p, t) in parts.iter_mut().zip(out) {
            p.push(t);
        }
    }
    let mut tables: Tables = std::array::from_fn(|i| Frame::concat(&parts[i].iter().collect::<Vec<_>>()));

    // TRUNCATED_FORMS: genes with a frame change in the exon their short form ends in,
    // reconstructed again in one reading frame, taken where complete with that exon short.
    let candidates: HashSet<(String, String, String)> = (0..tables[4].len())
        .filter(|&r| {
            let t = &tables[4];
            let (o, g) = (t.get(r, "organelle").unwrap_or(""), t.get(r, "gene").unwrap_or(""));
            truncated_form(o, g).is_some_and(|(exon, _)| t.get(r, "slot").unwrap_or("nan") == exon)
        })
        .filter_map(|r| gene_key(&tables[4], r))
        .collect();
    if !candidates.is_empty() {
        let mut again: [Vec<Frame>; 5] = Default::default();
        for (n, (key, batch)) in groups.iter().enumerate() {
            let sub: Vec<&Row> = batch
                .iter()
                .copied()
                .filter(|r| candidates.contains(&(r.species.clone(), r.organelle.clone(), r.gene.clone())))
                .collect();
            if !sub.is_empty() {
                let out = run_batch(key, &sub, &format!(".in_frame{n}"), true)?;
                for (p, t) in again.iter_mut().zip(out) {
                    p.push(t);
                }
            }
        }
        let redo: Tables = std::array::from_fn(|i| Frame::concat(&again[i].iter().collect::<Vec<_>>()));
        let (genes, exons) = (&redo[0], &redo[1]);
        let mut taken: HashSet<(String, String, String)> = HashSet::new();
        for r in 0..genes.len() {
            let Some(k) = gene_key(genes, r) else { continue };
            let Some((slot, max_bp)) = truncated_form(&k.1, &k.2) else { continue };
            let ex: Vec<usize> =
                (0..exons.len()).filter(|&e| gene_key(exons, e).as_ref() == Some(&k) && exons.get(e, "slot") == Some(slot)).collect();
            let complete = genes.get(r, "complete").unwrap_or("nan").to_lowercase() == "true";
            let span = |e: usize| -> Result<i64> {
                let n = |c: &str| exons.get(e, c).unwrap_or("").parse::<i64>().with_context(|| format!("exon {c}"));
                Ok(n("end")? - n("start")?)
            };
            if complete && ex.len() == 1 && span(ex[0])? <= max_bp {
                taken.insert(k);
            }
        }
        for (t, add) in tables.iter_mut().zip(&redo) {
            let on = |f: &Frame, r: usize| gene_key(f, r).is_some_and(|k| taken.contains(&k));
            let kept = t.filter_list(|r| !on(t, r));
            let added = add.filter_list(|r| on(add, r));
            *t = Frame::concat(&[&kept, &added]);
        }
        let names: BTreeSet<&str> = candidates.iter().map(|k| k.2.as_str()).collect();
        eprintln!(
            "[info] reconstruct: {} of {} genes with a frame change in their short form's exon ({}) taken in that form, in one reading frame",
            taken.len(),
            candidates.len(),
            names.into_iter().collect::<Vec<_>>().join(", ")
        );
    }

    // the frameshifts as pd.read_csv types them, with their recurrence among DToL assemblies
    let [genes, exons, junctions, edits, mut shifts] = tables;
    read_csv_booleans(&mut shifts);
    let own_plastid: HashSet<(String, String)> = rows
        .iter()
        .filter(|r| r.organelle == "pltd" && on_lineage_plastid_templates(&pipe, r, lineage_for(&r.species)))
        .map(|r| (r.species.clone(), r.gene.clone()))
        .collect();
    let shifts = editing::add_recurrence(&pipe, shifts, "reconstruction", |t, r| {
        let sp = t.get(r, "species").unwrap_or("");
        match t.get(r, "organelle") {
            Some("mito") => tl.of(lineage_for(sp)) != lin::DEFAULT,
            Some("pltd") => own_plastid.contains(&(sp.to_string(), t.get(r, "gene").unwrap_or("").to_string())),
            _ => false,
        }
    })?;
    for (t, name) in [genes, exons, junctions, edits, shifts].iter().zip(OUT_NAMES) {
        editing::write_table(t, &work_dir.join(format!("{name}.new.tsv")), &results_dir.join(format!("{name}.tsv")))?;
    }
    eprintln!("[info] reconstruct: merged into {} (full rewrite)", results_dir.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mito_spliced_as_reference_genes() {
        assert_eq!(mito_spliced(Some("angiosperm")), ["nad1", "nad2", "nad5", "rps3", "nad4", "nad7", "ccmFc", "cox2", "rpl2", "rps10"]);
        // liverwort leaves nad7 out and splices eight more
        let l = mito_spliced(Some("liverwort"));
        assert!(!l.contains(&"nad7") && l.contains(&"nad4L") && l.len() == 17);
        // any lineage: every extra once, sorted, after the angiosperm ones
        let any = mito_spliced(None);
        assert_eq!(&any[10..], ["atp1", "atp6", "atp9", "cob", "cox1", "cox3", "nad3", "nad4L", "rps14"]);
    }

    #[test]
    fn batches_sort_as_python_tuples() {
        let k = |stop, sites| Key { stop, reverse: None, slide: None, edit: None, sites, stop_margin: None };
        let mut v = vec![k(Some(2.5), false), k(None, true), k(None, false)];
        v.sort_by(|a, b| a.order().partial_cmp(&b.order()).unwrap());
        assert_eq!(v, [k(None, false), k(None, true), k(Some(2.5), false)]);
    }

    #[test]
    fn booleans_as_read_csv() {
        let mut t = Frame::new(&["near_end", "x"]);
        t.push_text(vec!["false".into(), "true".into()]);
        t.push_text(vec!["true".into(), "yes".into()]);
        read_csv_booleans(&mut t);
        assert_eq!(t.to_tsv(), "near_end\tx\nFalse\ttrue\nTrue\tyes\n");
    }
}
