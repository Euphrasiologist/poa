//! RNA editing: editing/scan.py of the Python poa (its docstrings have the why of each step).
//!
//! orfedit corrects each gene call that has a profile, under each species' reference lineage:
//! the default (angiosperm) profiles first, mito genes also against the moss and liverwort ones,
//! and each species takes the lineage its genes fit best (or the forced one); species that edit
//! where the default references do are corrected again at the editing-site costs; species left
//! on the default profiles are tried against the fern, horsetail and lycophyte ones, and one
//! found to be such a lineage is corrected again as it. The tables are built as pandas builds
//! them (crate::frame), since their column order and missing cells are part of the output.

pub mod manifest;
pub mod orfedit;

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};

use self::manifest::{GeneCall, Row};
use self::orfedit::{Opts, Orfedit, Tables};
use crate::frame::Frame;
use crate::{data, lineage as lin, pyfmt, tsv};

const ORGANELLES: [&str; 2] = ["mito", "pltd"];
const FLANK: i64 = 300;
const EDIT_PENALTY: f64 = 2.5;
/// orfedit's cost of a frame change inside a gene
const FRAMESHIFT_PENALTY: f64 = 20.0;
/// Started at the most upstream ATG of their open reading frame, on the default references only.
const UPSTREAM_START_GENES: [&str; 1] = ["atp6"];
/// Profile columns: a DToL frameshift this close in the same gene recurs.
const RECURRENCE_WINDOW: i64 = 5;
/// The last column of a profile that records where its references are edited (pssm.EDIT_COLUMN).
const EDIT_COLUMN: &str = "edit";
/// The lineages with plastid references of their own (reference_genes.LINEAGE_PLASTID).
pub(crate) const LINEAGE_PLASTID: [&str; 5] = ["fern", "horsetail", "lycophyte", "moss", "liverwort"];

/// Mito genes single-exon in angiosperms that `lineage` splices
/// (reference_genes.LINEAGE_EXTRA_SPLICED).
pub(crate) fn lineage_extra_spliced(lineage: &str) -> &'static [&'static str] {
    match lineage {
        "liverwort" => &["atp1", "atp9", "cob", "cox1", "cox3", "nad3", "nad4L", "rps14"],
        "fern" => &["atp1", "cox1", "rps14"],
        "horsetail" => &["cox1"],
        "lycophyte" => &["atp6", "atp9", "cob", "cox1", "cox3", "nad3", "rps14"],
        _ => &[],
    }
}

/// scan.lineage_spliced: those of the genes that have exon templates, which trans_splicing
/// reconstructs and editing leaves alone.
fn lineage_spliced(pipe: &Path, lineage: &str) -> BTreeSet<String> {
    let templates = lin::trans_splicing_reference(pipe, lineage).join("profiles");
    lineage_extra_spliced(lineage)
        .iter()
        .filter(|g| templates.join(g).join("whole_gene.pssm").exists())
        .map(|g| g.to_string())
        .collect()
}

fn strings(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

/// The options of scan()'s `flat`: the ordinary edit cost at every column.
fn flat() -> Opts {
    Opts {
        flank: FLANK,
        edit_penalty: EDIT_PENALTY,
        frameshift_penalty: FRAMESHIFT_PENALTY,
        stop_edit_penalty: None,
        reverse_edit_penalty: None,
        known_edit_penalty: None,
        novel_edit_penalty: None,
        upstream_start: Vec::new(),
        edited_stop: Vec::new(),
    }
}

/// ...and of its `opts`: the editing-site costs, for profiles that record the sites.
fn with_sites() -> Opts {
    Opts { known_edit_penalty: Some(lin::KNOWN_EDIT_PENALTY), novel_edit_penalty: Some(lin::NOVEL_EDIT_PENALTY), ..flat() }
}

/// How many distinct values (not missing) a column has (`Series.nunique()`).
fn n_unique(t: &Frame, col: &str) -> usize {
    (0..t.len()).filter_map(|r| t.get(r, col)).collect::<HashSet<_>>().len()
}

/// `t[~t["species"].isin(species)]`
fn without_species(t: &Frame, species: &BTreeSet<String>) -> Frame {
    t.filter(|r| !t.get(r, "species").is_some_and(|s| species.contains(s)))
}

/// `dict(zip(table["species"], table["lineage"]))`
fn lineage_map(table: &Frame) -> HashMap<String, String> {
    (0..table.len())
        .filter_map(|r| Some((table.get(r, "species")?.to_string(), table.get(r, "lineage").unwrap_or("").to_string())))
        .collect()
}

/// `table.loc[table["species"] == sp, col] = value`, for a column the table has.
fn set_where(table: &mut Frame, sp: &str, col: &str, value: &str) {
    let (s, c) = (table.idx("species").unwrap(), table.idx(col).unwrap());
    for row in &mut table.rows {
        if row[s].as_deref() == Some(sp) {
            row[c] = Some(value.to_string());
        }
    }
}

/// scan.keep_lineage: the rows of lineage `name`'s run that belong in the output - its own
/// species' mito rows, and for the default run everything that isn't mito as well.
fn keep_lineage(df: &Frame, lineages: &HashMap<String, String>, name: &str) -> Frame {
    if df.is_empty() {
        return df.clone();
    }
    let takes = |r: usize| {
        let l = df.get(r, "species").and_then(|s| lineages.get(s)).map_or(lin::DEFAULT, String::as_str);
        lin::reference(l) == name
    };
    let mito = |r: usize| df.get(r, "organelle") == Some("mito");
    if name == lin::DEFAULT { df.filter(|r| !mito(r) || takes(r)) } else { df.filter(|r| mito(r) && takes(r)) }
}

/// scan.site_columns: per column of a profile, whether its references are edited there, or None
/// for a profile that does not say.
fn site_columns(profile: &Path) -> Result<Option<Vec<bool>>> {
    let text = fs::read_to_string(profile).with_context(|| format!("reading {}", profile.display()))?;
    let mut lines = text.lines();
    match lines.next() {
        Some(h) if h.split('\t').next_back() == Some(EDIT_COLUMN) => {}
        _ => return Ok(None),
    }
    let mut out = Vec::new();
    for line in lines.filter(|l| !l.trim().is_empty()) {
        let v: f64 = line.split('\t').next_back().unwrap_or("").trim().parse().with_context(|| format!("{}: bad edit column", profile.display()))?;
        out.push(v > 0.0);
    }
    Ok(Some(out))
}

/// {species: [(organelle, (C-to-U edits at known columns, all of them))]}
type SiteCalls = BTreeMap<String, Vec<(String, (usize, usize))>>;

/// scan.known_site_calls: per species and organelle, the C-to-U edits orfedit called in genes
/// whose profile has editing sites; `rows`, the manifest they came from.
fn known_site_calls(edits: &Frame, rows: &[Row]) -> Result<SiteCalls> {
    let mut profile_of: HashMap<(String, String), PathBuf> = HashMap::new();
    for r in rows {
        let p = PathBuf::from(&r.profile);
        let stem = p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        profile_of.insert((r.organelle.clone(), stem), p);
    }
    let mut sites: HashMap<(String, String), Option<Vec<bool>>> = HashMap::new();
    for (k, p) in profile_of {
        sites.insert(k, site_columns(&p)?);
    }
    let mut out = SiteCalls::new();
    if edits.is_empty() {
        return Ok(out);
    }
    for r in (0..edits.len()).filter(|&r| edits.get(r, "edit") == Some("C>U")) {
        let (Some(sp), Some(org)) = (edits.get(r, "species"), edits.get(r, "organelle")) else { continue };
        let key = (org.to_string(), edits.get(r, "gene").unwrap_or("").to_string());
        let col: usize = edits.get(r, "profile_column").unwrap_or("").parse().context("orfedit edit profile_column")?;
        let Some(Some(columns)) = sites.get(&key) else { continue };
        let Some(&known) = columns.get(col) else { continue };
        let by_org = out.entry(sp.to_string()).or_default();
        match by_org.iter_mut().find(|(o, _)| o == org) {
            Some((_, c)) => *c = (c.0 + usize::from(known), c.1 + 1),
            None => by_org.push((org.to_string(), (usize::from(known), 1))),
        }
    }
    Ok(out)
}

/// The best (highest) score per (species, gene) of a table's mito rows (`groupby().max()`).
fn best_mito(df: &Frame) -> BTreeMap<(String, String), f64> {
    let mut out: BTreeMap<(String, String), f64> = BTreeMap::new();
    for r in 0..df.len() {
        if df.get(r, "organelle") != Some("mito") {
            continue;
        }
        let (Some(sp), Some(g)) = (df.get(r, "species"), df.get(r, "gene")) else { continue };
        let s = df.get(r, "score").map_or(f64::NAN, |s| s.parse().unwrap_or(f64::NAN));
        let m = out.entry((sp.to_string(), g.to_string())).or_insert(f64::NAN);
        if m.is_nan() || s > *m {
            *m = if s.is_nan() { *m } else { s };
        }
    }
    out
}

/// scan.assign_lineages: one row of lineage.tsv per species with mito calls, from each run's
/// gene calls ({lineage: calls}, in the order run).
fn assign_lineages(runs: &[(String, Tables)], forced: Option<&str>) -> Frame {
    let mut scores: BTreeMap<String, lin::Scores> = BTreeMap::new();
    for (name, run) in runs {
        let calls = &run[0];
        for r in (0..calls.len()).filter(|&r| calls.get(r, "organelle") == Some("mito")) {
            let (Some(sp), Some(g)) = (calls.get(r, "species"), calls.get(r, "gene")) else { continue };
            let s: f64 = calls.get(r, "score").map_or(f64::NAN, |s| s.parse().unwrap_or(f64::NAN));
            let by_lineage = scores.entry(sp.to_string()).or_default();
            if by_lineage.last().is_none_or(|(l, _)| l != name) {
                by_lineage.push((name.clone(), BTreeMap::new()));
            }
            let genes = &mut by_lineage.last_mut().unwrap().1;
            // Python's max(old, new): the old one unless the new one is larger
            let old = genes.get(g).copied().unwrap_or(f64::NEG_INFINITY);
            genes.insert(g.to_string(), if s > old { s } else { old });
        }
    }
    let mut table = Frame::new(&lin::COLUMNS);
    for (species, by_lineage) in &scores {
        let margins = lin::margins(by_lineage);
        let chosen = lin::choose(&margins, &lin::LINEAGES);
        let n = match margins.iter().find(|(l, _)| *l == chosen) {
            Some((_, (_, n))) => *n,
            None => margins.iter().map(|(_, (_, n))| *n).max().unwrap_or(0),
        };
        let mut row: Vec<String> = vec![String::new(); lin::COLUMNS.len()];
        row[0] = species.clone();
        row[1] = forced.unwrap_or(&chosen).to_string();
        row[2] = if forced.is_some() { "forced" } else { "auto" }.to_string();
        row[3] = n.to_string();
        for (l, (m, _)) in &margins {
            if let Some(i) = lin::COLUMNS.iter().position(|c| *c == format!("{l}_margin")) {
                row[i] = format!("{m:.3}");
            }
        }
        table.rows.push(row.into_iter().map(Some).collect());
    }
    table
}

/// The editing stage over one data root: scan.scan, unscoped (every species).
struct Scan<'a> {
    root: &'a Path,
    pipe: PathBuf,
    calls: Vec<GeneCall>,
    organelles: Vec<&'a str>,
    /// the dataset-built profiles, else the bundled ones
    profiles_dir: PathBuf,
    orf: Orfedit,
}

impl Scan<'_> {
    fn manifest(&self, organelles: &[&str], species: Option<&HashSet<String>>, dirs: &[PathBuf]) -> Result<Vec<Row>> {
        manifest::build_manifest(self.root, &self.calls, organelles, species, dirs)
    }

    /// add_recurrence for orfedit's frameshifts: none counted for a mito gene aligned to another
    /// lineage's profile.
    fn add_recurrence(&self, shifts: Frame, lineages: &HashMap<String, String>) -> Result<Frame> {
        add_recurrence(&self.pipe, shifts, "editing", |t, r| {
            let l = t.get(r, "species").and_then(|s| lineages.get(s)).map_or(lin::DEFAULT, String::as_str);
            t.get(r, "organelle") == Some("mito") && lin::reference(l) != lin::DEFAULT
        })
    }

    /// scan.correct: `species` (all if None) corrected under `lineage`: the three tables, the
    /// lineage table, and the default profiles' gene calls.
    fn correct(&mut self, lineage: &str, species: Option<&HashSet<String>>) -> Result<(Tables, Frame, Frame)> {
        let pipe = self.pipe.clone();
        let organelles = self.organelles.clone();
        // mito genes: the RefSeq profiles first; plastid genes: the RNA-edited DToL angiosperm
        // ones; then the dataset-built ones
        let dirs = [
            pipe.join("editing/reference/profiles_refseq"),
            lin::editing_profiles(&pipe, lin::DEFAULT),
            self.profiles_dir.clone(),
        ];
        let rows = self.manifest(&organelles, species, &dirs)?;
        let spliced_here = lineage_spliced(&pipe, lineage);
        let rows = manifest::without_genes(rows, &spliced_here);
        if rows.is_empty() {
            bail!("empty manifest - nothing to scan");
        }
        let stop = lin::stop_edit_penalty(lineage);
        let edited_stop = strings(lin::edited_stop_genes(lineage));
        let upstream = strings(&UPSTREAM_START_GENES);
        // first at the ordinary cost at every column: the lineages are chosen from these scores
        let default_opts = Opts { stop_edit_penalty: stop, upstream_start: upstream.clone(), edited_stop: edited_stop.clone(), ..flat() };
        let default_flat = self.orf.run(&rows, lin::DEFAULT, &default_opts)?;
        let mut runs: Vec<(String, Tables)> = vec![(lin::DEFAULT.to_string(), default_flat.clone())];
        // a lineage that borrows the default references has no other lineage's profiles to try
        if organelles.contains(&"mito") && lin::reference(lineage) != lin::DEFAULT {
            for name in &lin::LINEAGES[1..] {
                let lrows = self.manifest(&["mito"], species, &[lin::editing_profiles(&pipe, name)])?;
                if !lrows.is_empty() {
                    let o = Opts { edit_penalty: lin::edit_penalty(name).unwrap_or(EDIT_PENALTY), ..flat() };
                    let t = self.orf.run(&lrows, name, &o)?;
                    runs.push((name.to_string(), t));
                }
            }
        }
        // a lineage that borrows the default references but has editing profiles of its own
        let own_dir = lin::editing_profiles(&pipe, lineage);
        let mut own_parts: Vec<Tables> = Vec::new();
        if lin::BORROWS.contains(&lineage) {
            for &o in &organelles {
                if manifest::pssm_files(&own_dir.join(o)).is_empty() {
                    continue;
                }
                let lrows = manifest::without_genes(self.manifest(&[o], species, &[own_dir.clone()])?, &spliced_here);
                if lrows.is_empty() {
                    continue;
                }
                let rev = if o == "mito" { lin::reverse_edit_penalty(lineage) } else { None };
                let tag = if o == "mito" { lineage.to_string() } else { format!("{lineage}.{o}") };
                let opts = Opts {
                    edit_penalty: lin::edit_penalty(lineage).unwrap_or(EDIT_PENALTY),
                    stop_edit_penalty: stop,
                    reverse_edit_penalty: rev,
                    edited_stop: edited_stop.clone(),
                    ..flat()
                };
                let part = self.orf.run(&lrows, &tag, &opts)?;
                eprintln!("[info] scan_editing: {} {o} genes use {lineage} profiles", n_unique(&part[0], "gene"));
                own_parts.push(part);
            }
        }
        let concat_runs = |parts: &[&Tables]| -> Tables { std::array::from_fn(|i| Frame::concat(&parts.iter().map(|p| &p[i]).collect::<Vec<_>>())) };
        let mut own_run: Option<Tables> = (!own_parts.is_empty()).then(|| concat_runs(&own_parts.iter().collect::<Vec<_>>()));

        let forced = (lineage != "auto").then_some(lineage);
        let mut table = assign_lineages(&runs, forced);
        let mut lineages = lineage_map(&table);
        // the species on the default references that edit where those do: corrected again at
        // the editing-site costs; a species without mito calls has no row yet and gets one
        let counts = known_site_calls(&default_flat[1], &rows)?;
        let missing: Vec<&String> = counts.keys().filter(|s| !lineages.contains_key(*s)).collect();
        if !missing.is_empty() {
            for sp in missing {
                let mut row = vec![String::new(); lin::COLUMNS.len()];
                row[0] = sp.clone();
                row[1] = forced.unwrap_or(lin::DEFAULT).to_string();
                row[2] = if forced.is_some() { "forced" } else { "auto" }.to_string();
                row[3] = "0".to_string();
                table.rows.push(row.into_iter().map(Some).collect());
            }
            lineages = lineage_map(&table);
        }
        let site_species: BTreeSet<String> = counts
            .iter()
            .filter(|(sp, by_org)| lineages[*sp] == lin::DEFAULT && lin::follows_sites(by_org))
            .map(|(sp, _)| sp.clone())
            .collect();
        for (sp, by_org) in &counts {
            for (o, (known, n)) in by_org {
                set_where(&mut table, sp, &format!("{o}_site_calls"), &n.to_string());
                set_where(&mut table, sp, &format!("{o}_known_site_calls"), &known.to_string());
            }
            set_where(&mut table, sp, "edit_sites", if site_species.contains(sp) { "yes" } else { "no" });
        }
        if !site_species.is_empty() {
            let srows: Vec<Row> = rows.iter().filter(|r| site_species.contains(&r.species)).cloned().collect();
            let opts = Opts { stop_edit_penalty: stop, upstream_start: upstream.clone(), edited_stop: edited_stop.clone(), ..with_sites() };
            let again = self.orf.run(&srows, &format!("{}.sites", lin::DEFAULT), &opts)?;
            runs[0].1 = std::array::from_fn(|i| Frame::concat(&[&without_species(&default_flat[i], &site_species), &again[i]]));
            eprintln!("[info] scan_editing: {} species corrected at the editing-site costs", site_species.len());
        }
        // plastid genes of a lineage with plastid profiles of its own that does not borrow the
        // default references (moss, liverwort), for the species that take it
        if organelles.contains(&"pltd") {
            for name in &lin::LINEAGES[1..] {
                let pdir = lin::editing_profiles(&pipe, name);
                if !LINEAGE_PLASTID.contains(name) || manifest::pssm_files(&pdir.join("pltd")).is_empty() {
                    continue;
                }
                let taking: HashSet<String>;
                let takes = if forced == Some(*name) {
                    species
                } else {
                    taking = lineages.iter().filter(|(_, l)| l == name).map(|(s, _)| s.clone()).collect();
                    if taking.is_empty() {
                        continue;
                    }
                    Some(&taking)
                };
                let lrows = self.manifest(&["pltd"], takes, &[pdir])?;
                if lrows.is_empty() {
                    continue;
                }
                let o = Opts { edit_penalty: lin::edit_penalty(name).unwrap_or(EDIT_PENALTY), ..flat() };
                let part = self.orf.run(&lrows, &format!("{name}.pltd"), &o)?;
                eprintln!("[info] scan_editing: {} pltd genes use {name} profiles", n_unique(&part[0], "gene"));
                own_run = Some(match own_run {
                    None => part,
                    Some(prev) => concat_runs(&[&prev, &part]),
                });
            }
        }
        let mut tables: Vec<Frame> = Vec::with_capacity(3);
        for i in 0..3 {
            let mut parts: Vec<Frame> = runs.iter().map(|(name, run)| keep_lineage(&run[i], &lineages, name)).collect();
            if let Some(own) = &own_run {
                let o = &own[0];
                let key = |t: &Frame, r: usize| ["species", "organelle", "gene"].map(|c| t.get(r, c).map(String::from));
                let covered: HashSet<[Option<String>; 3]> = (0..o.len()).map(|r| key(o, r)).collect();
                parts = parts.iter().map(|p| p.filter_list(|r| !covered.contains(&key(p, r)))).collect();
            }
            let mut t = Frame::concat(&parts.iter().collect::<Vec<_>>());
            if i == 2 {
                t = self.add_recurrence(t, &lineages)?;
            }
            if let Some(own) = &own_run {
                // no DToL recurrence for these: the reference counts by the default profiles' columns
                let mut o = own[i].clone();
                if i == 2 {
                    let n = o.len();
                    o.set_col("dtol_assemblies", vec![Some(String::new()); n]);
                }
                t = Frame::concat(&[&t, &o]);
            }
            tables.push(t);
        }
        let tables: Tables = tables.try_into().expect("three tables");
        Ok((tables, table, default_flat[0].clone()))
    }

    /// scan.own_profile_margins: {species: [(lineage, (margin, genes))]} for each lineage of
    /// lin::DETECTED with mito profiles of its own: how much better the species' mito genes
    /// score against those than against the default profiles (each gene by its best copy; the
    /// mean, as pandas takes it, over the genes scored both ways).
    fn own_profile_margins(&mut self, species: &HashSet<String>, default_calls: &Frame) -> Result<BTreeMap<String, lin::Margins>> {
        let base = best_mito(default_calls);
        let mut out: BTreeMap<String, lin::Margins> = BTreeMap::new();
        for name in lin::DETECTED {
            let dirs = [lin::editing_profiles(&self.pipe, name)];
            let rows = manifest::without_genes(self.manifest(&["mito"], Some(species), &dirs)?, &lineage_spliced(&self.pipe, name));
            if rows.is_empty() {
                continue;
            }
            let own = best_mito(&self.orf.run(&rows, &format!("detect.{name}"), &flat())?[0]);
            // (own - base).dropna(), in index order, then per species
            let mut diffs: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
            for (k, o) in &own {
                if let Some(b) = base.get(k) {
                    let d = o - b;
                    if !d.is_nan() {
                        diffs.entry(&k.0).or_default().push(d);
                    }
                }
            }
            for (sp, d) in diffs {
                out.entry(sp.to_string()).or_default().push((name.to_string(), (pyfmt::np_mean(&d), d.len())));
            }
        }
        Ok(out)
    }
}

/// Writes `t` to `path` as scan.py does, through `to_csv` and then
/// io_utils.merge_species_scoped_tsv's read and write of the whole table.
pub(crate) fn write_table(t: &Frame, work: &Path, results: &Path) -> Result<()> {
    let text = t.to_tsv();
    fs::write(work, &text).with_context(|| format!("writing {}", work.display()))?;
    let tmp = results.with_extension("tsv.tmp");
    fs::write(&tmp, tsv::pandas_str_roundtrip(&text)).with_context(|| format!("writing {}", tmp.display()))?;
    fs::rename(&tmp, results)?;
    Ok(())
}

/// scan.add_recurrence: dtol_assemblies, how many DToL assemblies have a frameshift in the same
/// gene within RECURRENCE_WINDOW profile columns of each one in `shifts`, from the bundled
/// frameshifts_dtol.tsv's rows of `source` ("editing": orfedit's profiles; "reconstruction":
/// transsplice's whole-gene profiles, numbered differently). Empty where `no_count(shifts, row)`
/// (a gene aligned to profiles whose columns the reference does not use).
pub(crate) fn add_recurrence(
    pipe: &Path,
    mut shifts: Frame,
    source: &str,
    no_count: impl Fn(&Frame, usize) -> bool,
) -> Result<Frame> {
    let reference = pipe.join("editing/reference/frameshifts_dtol.tsv");
    if !reference.exists() || shifts.is_empty() {
        let n = shifts.len();
        shifts.set_col("dtol_assemblies", vec![None; n]);
        return Ok(shifts);
    }
    let text = fs::read_to_string(&reference)?;
    let mut lines = text.lines().filter(|l| !l.is_empty());
    let cols: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let at = |c: &str| cols.iter().position(|x| *x == c).with_context(|| format!("frameshifts_dtol.tsv: no {c} column"));
    let (src, org, gene, pc, n_asm) = (at("source")?, at("organelle")?, at("gene")?, at("profile_column")?, at("n_assemblies")?);
    let mut by_gene: HashMap<(String, String), Vec<(i64, i64)>> = HashMap::new();
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        if f.get(src) != Some(&source) {
            continue;
        }
        let num = |k: usize| -> Result<i64> { Ok(f.get(k).unwrap_or(&"").trim().parse()?) };
        by_gene.entry((f[org].to_string(), f[gene].to_string())).or_default().push((num(pc)?, num(n_asm)?));
    }
    let mut out = Vec::with_capacity(shifts.len());
    for r in 0..shifts.len() {
        if no_count(&shifts, r) {
            out.push(Some(String::new()));
            continue;
        }
        let col: i64 = shifts.get(r, "profile_column").unwrap_or("").parse().context("frameshift profile_column")?;
        let key = (shifts.get(r, "organelle").unwrap_or("").to_string(), shifts.get(r, "gene").unwrap_or("").to_string());
        let near: i64 = by_gene.get(&key).map_or(0, |g| g.iter().filter(|(c, _)| (c - col).abs() <= RECURRENCE_WINDOW).map(|(_, n)| n).sum());
        out.push(Some(near.to_string()));
    }
    shifts.set_col("dtol_assemblies", out);
    Ok(shifts)
}

/// `poa stage editing`: scan.scan(root, organelles, gene_calls=..., lineage=...) for every species
/// (the Python poa's `poa run` never scopes it to some).
pub fn run(root: &Path, organelles: &[String], gene_calls: Option<&Path>, lineage: &str) -> Result<()> {
    if let Some(o) = organelles.iter().find(|o| !ORGANELLES.contains(&o.as_str())) {
        bail!("unknown organelle {o:?}; expected one of {ORGANELLES:?}");
    }
    if !lin::is_choice(lineage) {
        bail!("unknown lineage {lineage:?}; expected auto, {}, {}", lin::LINEAGES.join(", "), lin::BORROWS.join(", "));
    }
    let analysis = root.join("analysis");
    let calls_path = gene_calls.map_or_else(|| analysis.join("denovo_annotation/results/gene_calls.tsv"), Path::to_path_buf);
    if !calls_path.exists() {
        bail!("missing {} - run the gene_calls stage first (or pass --gene-calls)", calls_path.display());
    }
    let calls = manifest::read_gene_calls(&calls_path)?;
    let pipe = data::pipeline_dir()?;
    let mut profiles_dir = analysis.join("editing/results/profiles");
    let built = fs::read_dir(&profiles_dir)
        .map(|rd| rd.flatten().any(|e| !manifest::pssm_files(&e.path()).is_empty()))
        .unwrap_or(false);
    if !built {
        // a dataset too small to build its own uses the bundled ones
        profiles_dir = pipe.join("editing/reference/profiles");
        eprintln!("[info] scan_editing: no dataset-built profiles, using bundled {}", profiles_dir.display());
    }
    let work_dir = analysis.join("editing/work");
    let results_dir = analysis.join("editing/results");
    fs::create_dir_all(&work_dir)?;
    fs::create_dir_all(&results_dir)?;
    let mut s = Scan {
        root,
        pipe,
        calls,
        organelles: organelles.iter().map(String::as_str).collect(),
        profiles_dir,
        orf: Orfedit::new(work_dir.clone()),
    };

    let (mut tables, mut table, default_calls) = s.correct(lineage, None)?;
    if lineage == "auto" && s.organelles.contains(&"mito") {
        // the lineages that sit on the default references, looked for among the species the
        // call above left on them; a species found to be one is corrected again as it
        let left: HashSet<String> =
            (0..table.len()).filter(|&r| table.get(r, "lineage") == Some(lin::DEFAULT)).filter_map(|r| table.get(r, "species").map(String::from)).collect();
        let margins = s.own_profile_margins(&left, &default_calls)?;
        let mut found: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
        for (sp, by_lineage) in &margins {
            for (name, (m, _)) in by_lineage {
                set_where(&mut table, sp, &format!("{name}_margin"), &format!("{m:.3}"));
            }
            let name = lin::choose(by_lineage, &lin::DETECTED);
            if name != lin::DEFAULT {
                let n = by_lineage.iter().find(|(l, _)| *l == name).map_or(0, |(_, (_, n))| *n);
                set_where(&mut table, sp, "n_genes", &n.to_string());
                found.entry(name).or_default().insert(sp.clone());
            }
        }
        for (name, sps) in &found {
            let filter: HashSet<String> = sps.iter().cloned().collect();
            let (again, _, _) = s.correct(name, Some(&filter))?;
            tables = std::array::from_fn(|i| Frame::concat(&[&without_species(&tables[i], sps), &again[i]]));
            for sp in sps {
                set_where(&mut table, sp, "lineage", name);
                // corrected again as that lineage, at the ordinary cost on the default profiles
                set_where(&mut table, sp, "edit_sites", "no");
            }
        }
    }
    let mut by_lineage: Vec<(String, usize)> = Vec::new();
    for r in 0..table.len() {
        let l = table.get(r, "lineage").unwrap_or("").to_string();
        match by_lineage.iter_mut().find(|(x, _)| *x == l) {
            Some((_, n)) => *n += 1,
            None => by_lineage.push((l, 1)),
        }
    }
    for (l, n) in by_lineage {
        eprintln!("[info] scan_editing: {n} species use {l} mito profiles");
    }
    for (t, name) in tables.iter().zip(["edited_gene_calls", "predicted_edits", "frameshifts"]) {
        write_table(t, &work_dir.join(format!("{name}.new.tsv")), &results_dir.join(format!("{name}.tsv")))?;
    }
    write_table(&table, &work_dir.join("lineage.new.tsv"), &results_dir.join("lineage.tsv"))?;
    eprintln!("[info] scan_editing: merged into {} (full rewrite)", results_dir.display());
    Ok(())
}
