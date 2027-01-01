//! Unitig coordinates for `poa run` with a GFA (the Python poa's unitig_coords package):
//!
//! - [`build_unitig_maps`] (unitig_map.py): where every GFA unitig lies on the contigs, and the raw
//!   unitig sequences as a FASTA. A contig whose header carries the assembler's walk (`path=`,
//!   oatk's Pathfinder) is placed by walking it, less each link's overlap; otherwise each unitig
//!   (or its reverse complement) is found in the contigs by exact match, with a symmetric trim
//!   allowed for the overlap a circular closure removes.
//! - [`linearization_qc`] (linearization_qc.py): how much of the graph's unique unitig content the
//!   contigs place, and how much of the contigs the placements explain.
//!
//! Files are read as Python's text mode reads them (`\n`, `\r\n` or `\r` end a line), and the
//! sequences are taken to be ASCII, so that positions in bytes are Python's positions in
//! characters.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;

use anyhow::{Context, Result, bail};
use memchr::memmem;

use crate::gff::unitig::{header_circular, header_value};
use crate::pyfmt::{py_lines, py_round, repr};
use crate::species;

/// Shortest unitig found by sequence match (a shorter one is never placed).
const MIN_SEQMATCH_BP: i64 = 50;
/// Most bases trimmed off each end of a unitig in a sequence match.
const MAX_TRIM_BP: i64 = 2000;

/// A GFA's segments in file order (a repeated name keeps its first place and its last sequence)
/// and each link's overlap in bp, recorded both ways round (read_gfa).
#[derive(Default)]
struct Graph {
    names: Vec<String>,
    seqs: HashMap<String, String>,
    overlaps: HashMap<(String, String, String, String), i64>,
}

/// Python's `%`: the remainder has the sign of the divisor.
fn py_mod(a: i64, n: i64) -> Result<i64> {
    if n == 0 {
        bail!("integer modulo by zero");
    }
    let r = a % n;
    Ok(if r != 0 && (r < 0) != (n < 0) { r + n } else { r })
}

fn flip(o: &str) -> Result<&'static str> {
    match o {
        "+" => Ok("-"),
        "-" => Ok("+"),
        _ => bail!("no orientation {o:?} (unitig_map.FLIP)"),
    }
}

/// The bp of a link's CIGAR: every `(\d+)M` summed.
fn cigar_overlap(cigar: &str) -> i64 {
    let b = cigar.as_bytes();
    let (mut total, mut run) = (0i64, None::<usize>);
    for (i, &c) in b.iter().enumerate() {
        if c.is_ascii_digit() {
            run.get_or_insert(i);
        } else {
            if c == b'M'
                && let Some(s) = run
            {
                total += cigar[s..i].parse::<i64>().unwrap_or(0);
            }
            run = None;
        }
    }
    total
}

fn field<'a>(parts: &[&'a str], i: usize, path: &Path) -> Result<&'a str> {
    parts.get(i).copied().with_context(|| format!("{}: a line with too few fields", path.display()))
}

fn read_gfa(path: &Path) -> Result<Graph> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut g = Graph::default();
    for line in py_lines(&text) {
        if line.starts_with("S\t") {
            let p: Vec<&str> = line.split('\t').collect();
            let (name, seq) = (field(&p, 1, path)?, field(&p, 2, path)?);
            if g.seqs.insert(name.to_string(), seq.to_string()).is_none() {
                g.names.push(name.to_string());
            }
        } else if line.starts_with("L\t") {
            let p: Vec<&str> = line.split('\t').collect();
            let (a, ao, b, bo) = (field(&p, 1, path)?, field(&p, 2, path)?, field(&p, 3, path)?, field(&p, 4, path)?);
            let bp = cigar_overlap(field(&p, 5, path)?);
            g.overlaps.insert((a.into(), ao.into(), b.into(), bo.into()), bp);
            g.overlaps.insert((b.into(), flip(bo)?.into(), a.into(), flip(ao)?.into()), bp);
        }
    }
    Ok(g)
}

/// A contig FASTA's headers (name, walk if it has one, circular) and sequences by name
/// (read_ctg_fasta; a gfatk resolve circuit's `path=` isn't used, its origin rule unverified).
struct Contigs {
    headers: Vec<(String, Option<String>, bool)>,
    names: Vec<String>,
    seqs: HashMap<String, String>,
}

fn read_ctg_fasta(path: &Path) -> Result<Contigs> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut c = Contigs { headers: Vec::new(), names: Vec::new(), seqs: HashMap::new() };
    let mut name: Option<String> = None;
    for line in py_lines(&text) {
        if let Some(header) = line.strip_prefix('>') {
            let n = header.split_whitespace().next().with_context(|| format!("{}: a header with no name", path.display()))?;
            let walk = if header.contains("resolver=gfatk_resolve") { None } else { header_value(header, "path") };
            c.headers.push((n.to_string(), walk.map(str::to_string), header_circular(header)));
            if c.seqs.insert(n.to_string(), String::new()).is_none() {
                c.names.push(n.to_string());
            }
            name = Some(n.to_string());
        } else if let Some(n) = &name {
            c.seqs.get_mut(n).unwrap().push_str(line);
        }
    }
    Ok(c)
}

/// A unitig placement: (unitig, contig start, contig end, strand), 0-based half-open; on a
/// circular contig the end can lie past the contig's length.
type Placement = (String, i64, i64, String);

/// walk_path: the placements of a contig's walk, or none if a segment or link along it is missing.
fn walk_path(walk: &str, circular: bool, g: &Graph) -> Result<Option<Vec<Placement>>> {
    let mut steps: Vec<(String, String)> = Vec::new();
    for tok in walk.split(',') {
        let Some((at, _)) = tok.char_indices().next_back() else { bail!("an empty step in path={walk}") };
        steps.push((tok[..at].to_string(), tok[at..].to_string()));
    }
    let mut placements = Vec::new();
    let mut pos = 0i64;
    for (i, (seg, orient)) in steps.iter().enumerate() {
        let Some(seq) = g.seqs.get(seg) else { return Ok(None) };
        if i > 0 {
            let (ps, po) = &steps[i - 1];
            let Some(&ov) = g.overlaps.get(&(ps.clone(), po.clone(), seg.clone(), orient.clone())) else { return Ok(None) };
            pos -= ov;
        }
        let len = seq.len() as i64;
        placements.push((seg.clone(), pos, pos + len, orient.clone()));
        pos += len;
    }
    if circular {
        // oatk trims the closing link's overlap off the start of the first unitig, so the origin
        // sits that far into it, and the first placement wraps across the origin
        let (l, f) = (steps.last().unwrap(), &steps[0]);
        let Some(&closing) = g.overlaps.get(&(l.0.clone(), l.1.clone(), f.0.clone(), f.1.clone())) else { return Ok(None) };
        let ctg_len = pos - closing;
        let mut moved = Vec::with_capacity(placements.len());
        for (seg, a, b, strand) in placements {
            let s = py_mod(a - closing, ctg_len)?;
            moved.push((seg, s, s + (b - a), strand));
        }
        placements = moved;
    }
    Ok(Some(placements))
}

fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|c| match c {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            b'N' => 'N',
            b'a' => 't',
            b'c' => 'g',
            b'g' => 'c',
            b't' => 'a',
            b'n' => 'n',
            other => other as char,
        })
        .collect()
}

/// _hits: every start of `sub` in the self-doubled contig before its length, overlapping ones too.
fn hits(doubled: &[u8], hay_len: usize, sub: &[u8]) -> Vec<i64> {
    let finder = memmem::Finder::new(sub);
    let (mut out, mut start) = (Vec::new(), 0);
    while start <= doubled.len() {
        match finder.find(&doubled[start..]) {
            Some(p) if start + p < hay_len => {
                out.push((start + p) as i64);
                start += p + 1;
            }
            _ => break,
        }
    }
    out
}

/// find_all_with_tolerance: the starts of `needle` in a self-doubled contig with the smallest
/// symmetric trim (up to `max_trim`) that gives a hit; hits shrink as the trim grows, so a binary
/// search finds it. Starts are those of the untrimmed needle, modulo the contig length.
fn find_with_tolerance(doubled: &[u8], hay_len: usize, needle: &[u8], max_trim: i64) -> (Vec<i64>, i64) {
    let n = needle.len() as i64;
    let max_trim = max_trim.min((n - MIN_SEQMATCH_BP).div_euclid(2));
    if max_trim < 0 {
        return (Vec::new(), 0);
    }
    let exact = hits(doubled, hay_len, needle);
    if !exact.is_empty() {
        return (exact, 0);
    }
    let middle = |t: i64| &needle[t as usize..(n - t) as usize];
    if max_trim == 0 || hits(doubled, hay_len, middle(max_trim)).is_empty() {
        return (Vec::new(), 0);
    }
    let (mut lo, mut hi) = (0, max_trim); // lo misses, hi hits
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if hits(doubled, hay_len, middle(mid)).is_empty() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let len = hay_len as i64;
    (hits(doubled, hay_len, middle(hi)).into_iter().map(|p| (p - hi).rem_euclid(len)).collect(), hi)
}

/// graph_coverage.unitig_content_placed: the share (0-1) of a graph's unitig bp found in a contig
/// FASTA, either strand, with the trim tolerance of the unitig maps. The gate of the gfatk resolve
/// promotions (`poa dataset promote` and `restore`).
pub(crate) fn unitig_content_placed(gfa: &Path, ctg_fasta: &Path) -> Result<f64> {
    let g = read_gfa(gfa)?;
    let c = read_ctg_fasta(ctg_fasta)?;
    let total: i64 = g.names.iter().map(|n| g.seqs[n].len() as i64).sum();
    if total == 0 || c.seqs.is_empty() {
        return Ok(0.0);
    }
    let doubled: Vec<(Vec<u8>, usize)> = c
        .names
        .iter()
        .map(|n| {
            let s = c.seqs[n].as_bytes();
            ([s, s].concat(), s.len())
        })
        .collect();
    let mut placed = 0i64;
    for n in &g.names {
        let useq = &g.seqs[n];
        let max_trim = MAX_TRIM_BP.min(useq.len() as i64 / 4);
        let rc = revcomp(useq);
        let found = doubled.iter().any(|(d, len)| {
            [useq.as_bytes(), rc.as_bytes()].iter().any(|needle| !find_with_tolerance(d, *len, needle, max_trim).0.is_empty())
        });
        if found {
            placed += useq.len() as i64;
        }
    }
    Ok(placed as f64 / total as f64)
}

fn mtime(p: &Path) -> Result<std::time::SystemTime> {
    Ok(fs::metadata(p).with_context(|| format!("reading {}", p.display()))?.modified()?)
}

/// build_one: one assembly's unitig map and unitig FASTA; returns the outcome counted in the log.
fn build_one(species: &str, organelle: &str, gfa: &Path, ctg: &Path, map_dir: &Path, fasta_dir: &Path, force: bool) -> Result<&'static str> {
    let map_out = map_dir.join(format!("{species}.{organelle}.tsv"));
    let fasta_out = fasta_dir.join(format!("{species}.{organelle}.unitig.fasta"));
    // a map older than its inputs is stale (the genome was swapped in place) and is rebuilt
    if !force
        && fasta_out.exists()
        && fs::metadata(&map_out).is_ok_and(|m| m.len() > 0)
        && mtime(&map_out)? >= mtime(gfa)?.max(mtime(ctg)?)
    {
        return Ok("skipped");
    }
    let g = read_gfa(gfa)?;
    if g.names.is_empty() {
        return Ok("no_segments");
    }
    let mut fasta = String::new();
    for n in &g.names {
        fasta.push_str(&format!(">{n}\n{}\n", g.seqs[n]));
    }
    fs::write(&fasta_out, fasta).with_context(|| format!("writing {}", fasta_out.display()))?;

    let c = read_ctg_fasta(ctg)?;
    let mut rows = vec!["unitig\tunitig_length\tctg_seqid\tctg_start\tctg_end\tstrand\tsource\tmatch_trim".to_string()];
    let any_path_header = c.headers.iter().any(|h| h.1.is_some());
    let mut any_walked = false;
    for (seqid, walk, circular) in &c.headers {
        let Some(walk) = walk else { continue };
        let Some(placements) = walk_path(walk, *circular, &g)? else { continue };
        any_walked = true;
        for (u, a, b, strand) in placements {
            rows.push(format!("{u}\t{}\t{seqid}\t{a}\t{b}\t{strand}\tpath\t0", g.seqs[&u].len()));
        }
    }
    if !any_walked {
        let doubled: HashMap<&str, Vec<u8>> =
            c.names.iter().map(|n| (n.as_str(), [c.seqs[n].as_bytes(), c.seqs[n].as_bytes()].concat())).collect();
        for u in &g.names {
            let useq = &g.seqs[u];
            let max_trim = MAX_TRIM_BP.min(useq.len() as i64 / 4);
            let u_rc = revcomp(useq);
            for cid in &c.names {
                let hay_len = c.seqs[cid].len();
                for (strand, needle) in [("+", useq.as_bytes()), ("-", u_rc.as_bytes())] {
                    let (positions, trim) = find_with_tolerance(&doubled[cid.as_str()], hay_len, needle, max_trim);
                    for p in positions {
                        rows.push(format!("{u}\t{}\t{cid}\t{p}\t{}\t{strand}\tseqmatch\t{trim}", useq.len(), p + useq.len() as i64));
                    }
                }
            }
        }
    }
    fs::write(&map_out, rows.join("\n") + "\n").with_context(|| format!("writing {}", map_out.display()))?;
    Ok(if any_walked {
        "built_path"
    } else if any_path_header {
        "built_seqmatch_path_failed"
    } else {
        "built_seqmatch"
    })
}

/// build_unitig_maps: a unitig map (results/unitig_map/SPECIES.ORGANELLE.tsv) and unitig FASTA
/// (results/unitig_fasta/SPECIES.ORGANELLE.unitig.fasta) under analysis/unitig_coords/ for every
/// assembly of the data root `root` that has a GFA (and a QC status in `qc_status`, if the data
/// root has a QC table).
///
/// # Errors
/// A missing data root, an unreadable input, a link whose orientation is neither `+` nor `-`, or
/// a walk with an empty step.
pub fn build_unitig_maps(root: &Path, organelles: &[String], qc_status: &[String], force: bool) -> Result<()> {
    species::check_organelles(organelles)?;
    let qc = species::qc_eligible(root, qc_status)?;
    let results = root.join("analysis/unitig_coords/results");
    let (map_dir, fasta_dir) = (results.join("unitig_map"), results.join("unitig_fasta"));
    fs::create_dir_all(&map_dir)?;
    fs::create_dir_all(&fasta_dir)?;
    for organelle in organelles {
        let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
        let mut path_failed = Vec::new();
        for a in species::assemblies(root, organelle, qc.as_ref())? {
            let Some(gfa) = &a.gfa else { continue };
            let outcome = build_one(&a.species, organelle, gfa, &a.ctg_fasta, &map_dir, &fasta_dir, force)?;
            *counts.entry(outcome).or_insert(0) += 1;
            if outcome == "built_seqmatch_path_failed" {
                path_failed.push(a.species.clone());
            }
        }
        let summary: Vec<String> = counts.iter().map(|(k, v)| format!("{k}={v}")).collect();
        eprintln!("[info] build_unitig_map: {organelle}: {} -> {}", summary.join(" "), map_dir.display());
        path_failed.sort();
        for sp in path_failed {
            eprintln!("[warn] {sp}.{organelle}: path= header present but unwalkable, fell back to seqmatch");
        }
    }
    Ok(())
}

/// A tab-separated table with a header, read as csv.DictReader reads one (blank lines skipped;
/// no quoting in these tables).
pub(crate) struct Table {
    cols: Vec<String>,
    pub(crate) rows: Vec<Vec<String>>,
}

impl Table {
    pub(crate) fn read(path: &Path) -> Result<Table> {
        let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut lines = py_lines(&text).into_iter().filter(|l| !l.is_empty());
        let cols = lines.next().map(|h| h.split('\t').map(str::to_string).collect()).unwrap_or_default();
        let rows = lines.map(|l| l.split('\t').map(str::to_string).collect()).collect();
        Ok(Table { cols, rows })
    }

    pub(crate) fn col(&self, name: &str) -> Option<usize> {
        self.cols.iter().position(|c| c == name)
    }

    /// `row.get(name)`: none for a missing column or a short row.
    pub(crate) fn get<'a>(&self, row: &'a [String], name: &str) -> Option<&'a str> {
        self.col(name).and_then(|i| row.get(i)).map(String::as_str)
    }

    /// `row[name]`, which must be there.
    pub(crate) fn req<'a>(&self, row: &'a [String], name: &str) -> Result<&'a str> {
        self.get(row, name).with_context(|| format!("no {name} in a row"))
    }

    /// `int(row[name])`.
    pub(crate) fn int(&self, row: &[String], name: &str) -> Result<i64> {
        let s = self.req(row, name)?;
        s.trim().parse().with_context(|| format!("{name}: not an integer: {s:?}"))
    }

    /// `int(row.get(name) or 0)`.
    pub(crate) fn int_or_0(&self, row: &[String], name: &str) -> Result<i64> {
        match self.get(row, name) {
            None | Some("") => Ok(0),
            Some(s) => s.trim().parse().with_context(|| format!("{name}: not an integer: {s:?}")),
        }
    }
}

/// fasta_lengths: sequence length by record name (stripped lines; a repeated name restarts).
pub(crate) fn fasta_lengths(path: &Path) -> Result<HashMap<String, i64>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut out: HashMap<String, i64> = HashMap::new();
    let mut name: Option<String> = None;
    for line in py_lines(&text) {
        if let Some(h) = line.strip_prefix('>') {
            let n = h.split_whitespace().next().with_context(|| format!("{}: a header with no name", path.display()))?;
            out.insert(n.to_string(), 0);
            name = Some(n.to_string());
        } else if let Some(n) = &name {
            *out.get_mut(n).unwrap() += line.trim().len() as i64;
        }
    }
    Ok(out)
}

fn merge_intervals(mut ivs: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
    ivs.sort();
    let mut merged: Vec<(i64, i64)> = Vec::new();
    for (s, e) in ivs {
        match merged.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => merged.push((s, e)),
        }
    }
    merged
}

const QC_COLUMNS: [&str; 14] = [
    "species",
    "organelle",
    "map_source",
    "ctg_length_bp",
    "n_unitigs",
    "total_unitig_bp",
    "pct_unitig_content_placed",
    "n_orphan_unitigs",
    "n_multicopy_unitigs",
    "pct_ctg_explained_by_unitigs",
    "qc_status",
    "any_circular",
    "core_gene_pct",
    "n_contigs",
];

/// evaluate_one: the first ten columns of one assembly's row.
fn evaluate_one(species: &str, organelle: &str, ctg_fasta: &Path, map_path: &Path, unitig_fasta: &Path) -> Result<Vec<String>> {
    let ctg_lengths = fasta_lengths(ctg_fasta)?;
    let ctg_len: i64 = ctg_lengths.values().sum();
    // the unitig FASTA is the complete list: the map has rows only for placed unitigs
    let unitig_lengths = fasta_lengths(unitig_fasta)?;
    let map = Table::read(map_path)?;
    let mut placements: HashMap<&str, usize> = HashMap::new();
    let mut intervals: HashMap<&str, Vec<(i64, i64)>> = HashMap::new();
    let mut sources: HashSet<&str> = HashSet::new();
    for row in &map.rows {
        let (u, seqid) = (map.req(row, "unitig")?, map.req(row, "ctg_seqid")?);
        let (start, end) = (map.int(row, "ctg_start")?, map.int(row, "ctg_end")?);
        *placements.entry(u).or_insert(0) += 1;
        // a trimmed seqmatch hit only verifies its middle
        let trim = map.int_or_0(row, "match_trim")?;
        let (start, end) = (start + trim, end - trim);
        sources.extend(map.get(row, "source"));
        // a hit across a circular join ends past the contig: split it at the origin
        let clen = ctg_lengths.get(seqid).copied().unwrap_or(0);
        let ivs = intervals.entry(seqid).or_default();
        if clen != 0 && end > clen {
            ivs.push((start, clen));
            ivs.push((0, (end - clen).min(clen)));
        } else {
            ivs.push((start, end));
        }
    }
    let total_unitig_bp: i64 = unitig_lengths.values().sum();
    let placed_unitig_bp: i64 = placements.keys().map(|u| unitig_lengths.get(*u).copied().unwrap_or(0)).sum();
    let n_orphan = unitig_lengths.keys().filter(|u| !placements.contains_key(u.as_str())).count();
    let n_multicopy = placements.values().filter(|&&n| n > 1).count();
    let covered_bp: i64 = intervals.into_values().flat_map(merge_intervals).map(|(s, e)| e - s).sum();
    let mut sources: Vec<&str> = sources.into_iter().filter(|s| !s.is_empty()).collect();
    sources.sort();
    let pct = |a: i64, b: i64| repr(if b != 0 { py_round((100 * a) as f64 / b as f64, 2) } else { 0.0 });
    Ok(vec![
        species.to_string(),
        organelle.to_string(),
        if sources.is_empty() { "none".to_string() } else { sources.join(",") },
        ctg_len.to_string(),
        unitig_lengths.len().to_string(),
        total_unitig_bp.to_string(),
        pct(placed_unitig_bp, total_unitig_bp),
        n_orphan.to_string(),
        n_multicopy.to_string(),
        pct(covered_bp, ctg_len),
    ])
}

/// linearization_qc: analysis/unitig_coords/results/linearization_qc.tsv, a row for every
/// assembly of the data root `root` with a unitig map, with the dataset QC table's columns for
/// it where there is one.
///
/// # Errors
/// A missing data root, or an unreadable or malformed input.
pub fn linearization_qc(root: &Path, organelles: &[String]) -> Result<()> {
    species::check_organelles(organelles)?;
    let analysis = root.join("analysis");
    let qc_path = analysis.join("qc_basic_stats/results/qc_summary.tsv");
    let qc = if qc_path.exists() { Some(Table::read(&qc_path)?) } else { None };
    let results = analysis.join("unitig_coords/results");
    let mut out = QC_COLUMNS.join("\t") + "\n";
    let mut n = 0;
    for organelle in organelles {
        for a in species::assemblies(root, organelle, None)? {
            let map_path = results.join(format!("unitig_map/{}.{organelle}.tsv", a.species));
            let fasta = results.join(format!("unitig_fasta/{}.{organelle}.unitig.fasta", a.species));
            if !map_path.exists() || !fasta.exists() {
                continue;
            }
            let mut row = evaluate_one(&a.species, organelle, &a.ctg_fasta, &map_path, &fasta)?;
            // the last of the rows for this assembly, as a dict built from them keeps
            let qc_row = qc.as_ref().and_then(|t| {
                t.rows.iter().rev().find(|r| t.get(r, "species") == Some(a.species.as_str()) && t.get(r, "organelle") == Some(organelle.as_str()))
            });
            for c in ["status", "any_circular", "core_gene_pct", "n_contigs"] {
                row.push(qc_row.and_then(|r| qc.as_ref().unwrap().get(r, c)).unwrap_or("").to_string());
            }
            out.push_str(&(row.join("\t") + "\n"));
            n += 1;
        }
    }
    let out_path = results.join("linearization_qc.tsv");
    fs::create_dir_all(&results)?;
    fs::write(&out_path, out).with_context(|| format!("writing {}", out_path.display()))?;
    eprintln!("[info] linearization_qc: {n} rows -> {}", out_path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigars_and_python_modulo() {
        assert_eq!(cigar_overlap("1304M"), 1304);
        assert_eq!(cigar_overlap("10M5I3M"), 13);
        assert_eq!(cigar_overlap("*"), 0);
        assert_eq!(cigar_overlap("12"), 0);
        assert_eq!(py_mod(-5, 100).unwrap(), 95);
        assert_eq!(py_mod(5, -3).unwrap(), -1);
        assert!(py_mod(1, 0).is_err());
    }

    #[test]
    fn hits_overlap_and_stop_at_the_origin() {
        let ctg = b"AAAAC";
        let doubled = [ctg.as_slice(), ctg].concat();
        assert_eq!(hits(&doubled, 5, b"AA"), [0, 1, 2]);
        // across the join: CA at 4
        assert_eq!(hits(&doubled, 5, b"CA"), [4]);
    }

    #[test]
    fn walks_a_circular_path() {
        // two 10 bp segments overlapping by 2 each way: a 16 bp circle
        let mut g = Graph::default();
        for (n, s) in [("u1", "ACGTACGTAA"), ("u2", "AATTGGCCAC")] {
            g.names.push(n.into());
            g.seqs.insert(n.into(), s.into());
        }
        for (a, ao, b, bo) in [("u1", "+", "u2", "+"), ("u2", "+", "u1", "+")] {
            g.overlaps.insert((a.into(), ao.into(), b.into(), bo.into()), 2);
        }
        let p = walk_path("u1+,u2+", true, &g).unwrap().unwrap();
        assert_eq!(p, [("u1".into(), 14, 24, "+".into()), ("u2".into(), 6, 16, "+".into())]);
        assert!(walk_path("u1+,u3+", false, &g).unwrap().is_none());
        assert!(walk_path("u1+,,u2+", false, &g).is_err());
    }
}
