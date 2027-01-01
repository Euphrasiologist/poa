//! The linearisation steps that change data/ (the Python poa's linearize/src/05, 06 and 07):
//! promote a gfatk resolve circuit to a species' contig FASTA where oatk left none, give the
//! promoted contigs gene calls from oatk's own nhmmscan hits, and put oatk Pathfinder's contigs
//! back where they went missing (or undo a promotion that placed too little of its graph).
//! Replaced files move to the species' superseded/; nothing is deleted.

use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::LazyLock;
use std::time::{Duration, Instant};

use anyhow::{Context, Result, bail};
use regex::Regex;

use super::linear::CIRCUIT_RE;
use super::table::{Table, V};
use crate::frame::Frame;
use crate::pyfmt::{py_lines, py_round, repr};
use crate::sample_qc::which;
use crate::species::{self, data_dir};
use crate::unitig_coords::unitig_content_placed;

/// Share of the graph's unique unitig bp a gfatk circuit must place to stand. Mito graphs carry
/// plastid-derived and foreign low-coverage unitigs, so less is expected there.
fn gate(organelle: &str) -> f64 {
    if organelle == "pltd" { 0.90 } else { 0.70 }
}
const PATHFINDER_TIMEOUT: Duration = Duration::from_secs(300);
/// Where the Python's 07_restore_pathfinder.py looks for oatk's pathfinder when it is not on PATH.
pub(crate) const PATHFINDER_DEFAULT: &str = "/software/team301/oatk/pathfinder";
/// The per-species files a promotion archives, in the order the Python archives them.
const ARCHIVED: [(&str, &str); 4] = [("ctg_bed", ".ORG.ctg.bed"), ("ctg_fasta", ".ORG.ctg.fasta"), ("bed", ".ORG.bed"), ("annot", ".annot_ORG.txt")];
const LOG_COLS: [&str; 8] = ["species", "organelle", "promoted", "reason", "n_circuits", "total_bp", "annotation_status", "archived_files"];
const RESTORE_COLS: [&str; 11] = [
    "species",
    "organelle",
    "current",
    "action",
    "reason",
    "regen_contigs",
    "regen_circular",
    "reproduces_original",
    "kept_bp",
    "dropped_secondary",
    "circuit_graph_placed",
];

static NV1_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"\bnv=1\b").unwrap());
static CIRCUIT_LOG_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Circuit (\d+): (\d+) segments, (\d+) bp, path=(\S+)").unwrap());
static HEADER_PATH_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"resolver=gfatk_resolve source_header=\S*?_circuit\d+:\S*?:path=(\S+)").unwrap());
static M_CIGAR_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^(\d+)M$").unwrap());

/// A suffix such as `.ORG.ctg.bed` for one organelle.
fn suffix(pattern: &str, organelle: &str) -> String {
    pattern.replace("ORG", organelle)
}

/// The local time as `%Y%m%d_%H%M%S`, as the promotion logs are named.
fn timestamp() -> String {
    // SAFETY: time and localtime_r only write to the struct passed in
    let tm = unsafe {
        let t = libc::time(std::ptr::null_mut());
        let mut tm: libc::tm = std::mem::zeroed();
        libc::localtime_r(&t, &mut tm);
        tm
    };
    format!("{:04}{:02}{:02}_{:02}{:02}{:02}", tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec)
}

/// A directory under $TMPDIR, removed when dropped.
struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Result<TempDir> {
        static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let p = std::env::temp_dir().join(format!("poa-{tag}-{}-{n}", std::process::id()));
        fs::create_dir_all(&p).with_context(|| format!("creating {}", p.display()))?;
        Ok(TempDir(p))
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn read_text(path: &Path) -> Result<String> {
    let b = fs::read(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(String::from_utf8_lossy(&b).into_owned())
}

fn nonempty(p: &Path) -> bool {
    fs::metadata(p).is_ok_and(|m| m.len() > 0)
}

/// Python's `for line in open(path)`: lines with their ending (\r\n and \r read as \n), the
/// last without one if the file has none.
fn lines_keepends(text: &str) -> Vec<String> {
    let mut out: Vec<String> = py_lines(text).into_iter().map(|l| format!("{l}\n")).collect();
    if !text.is_empty() && !text.ends_with(['\n', '\r'])
        && let Some(last) = out.last_mut()
    {
        last.pop();
    }
    out
}

/// The entries of DIR whose names end in SUFFIX, in directory order (as pathlib's glob gives
/// them); none if DIR doesn't exist.
fn glob_suffix(dir: &Path, suffix: &str) -> Vec<PathBuf> {
    let Ok(rd) = fs::read_dir(dir) else { return Vec::new() };
    rd.filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_str().is_some_and(|n| n.ends_with(suffix)))
        .map(|e| e.path())
        .collect()
}

fn name_of(p: &Path) -> String {
    p.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
}

/// shutil.move within a filesystem, making the destination's directory first.
fn move_file(src: &Path, dst: &Path) -> Result<()> {
    fs::rename(src, dst).with_context(|| format!("moving {} to {}", src.display(), dst.display()))
}

/// A resolved circuit from a gfatk resolve FASTA.
struct Circuit {
    header: String,
    seq: String,
    n_segments: i64,
    bp: i64,
}

/// parse_circuits: the circuits of a gfatk resolve FASTA (bubble arms and unparsed headers left
/// out); none for a missing or empty file.
fn parse_circuits(path: &Path) -> Result<Vec<Circuit>> {
    if !nonempty(path) {
        return Ok(Vec::new());
    }
    let text = read_text(path)?;
    let mut out = Vec::new();
    let mut cur: Option<(String, String, Option<(i64, i64)>)> = None;
    let mut finish = |cur: Option<(String, String, Option<(i64, i64)>)>| {
        if let Some((header, seq, Some((n_segments, bp)))) = cur {
            out.push(Circuit { header, seq, n_segments, bp });
        }
    };
    for line in py_lines(&text) {
        if let Some(h) = line.strip_prefix('>') {
            finish(cur.take());
            let header = h.trim().to_string();
            let meta = if header.starts_with("bubble_arm:") {
                None
            } else {
                match CIRCUIT_RE.captures(&header) {
                    Some(m) => Some((m["n_segments"].parse()?, m["bp"].parse()?)),
                    None => None,
                }
            };
            cur = Some((header, String::new(), meta));
        } else if let Some((_, seq, _)) = cur.as_mut() {
            seq.push_str(line.trim());
        }
    }
    finish(cur);
    Ok(out)
}

/// resolve_version: the gfatk version recorded beside a resolve FASTA (SPECIES.resolve.version).
fn resolve_version(fasta: &Path) -> Result<Option<String>> {
    let name = name_of(fasta);
    let v = fasta.with_file_name(format!("{}.version", name.strip_suffix(".fasta").unwrap_or(&name)));
    if !v.exists() {
        return Ok(None);
    }
    Ok(Some(read_text(&v)?.trim().to_string()).filter(|s| !s.is_empty()))
}

/// write_promoted_fasta: the circuits as ctg000001c.. with oatk-style headers, 70 bases a line.
fn write_promoted_fasta(path: &Path, circuits: &[Circuit], version: Option<&str>) -> Result<()> {
    let mut s = String::new();
    for (i, c) in circuits.iter().enumerate() {
        s += &format!(
            ">ctg{:06}c length={} nv={} circular=true resolver=gfatk_resolve source_header={}{}\n",
            i + 1,
            c.bp,
            c.n_segments,
            c.header,
            version.map_or(String::new(), |v| format!(" gfatk_version={v}"))
        );
        let chars: Vec<char> = c.seq.chars().collect();
        for chunk in chars.chunks(70) {
            s.extend(chunk);
            s.push('\n');
        }
    }
    if let Some(d) = path.parent() {
        fs::create_dir_all(d)?;
    }
    super::table::write_atomic(path, &s)
}

/// archive_old_files: move the species' oatk files for this organelle into superseded/.
fn archive_old_files(species_dir: &Path, prefix: &str, organelle: &str) -> Result<Vec<&'static str>> {
    let mut archived = Vec::new();
    let sup = species_dir.join("superseded");
    for (key, pattern) in ARCHIVED {
        let name = format!("{prefix}{}", suffix(pattern, organelle));
        let f = species_dir.join(&name);
        if f.exists() {
            fs::create_dir_all(&sup)?;
            move_file(&f, &sup.join(&name))?;
            archived.push(key);
        }
    }
    Ok(archived)
}

/// A FASTA record as read_records keeps it: the header line and the sequence lines, with endings.
type Record = (String, Vec<String>);

fn read_records(path: &Path) -> Result<Vec<Record>> {
    let mut recs: Vec<Record> = Vec::new();
    for line in lines_keepends(&read_text(path)?) {
        if line.starts_with('>') {
            recs.push((line, Vec::new()));
        } else if let Some(r) = recs.last_mut() {
            r.1.push(line);
        }
    }
    Ok(recs)
}

/// header_field: the value of the first `KEY=` token of a header.
fn header_field<'a>(header: &'a str, key: &str) -> Option<&'a str> {
    header.split_whitespace().find_map(|t| t.strip_prefix(key).and_then(|r| r.strip_prefix('=')))
}

/// A record's name: the first word after '>'.
fn record_id(header: &str) -> String {
    header.get(1..).unwrap_or("").split_whitespace().next().unwrap_or("").to_string()
}

/// data_lines: a file's lines that aren't comments, or None for no file.
fn data_lines(path: Option<&Path>) -> Result<Option<Vec<String>>> {
    match path {
        Some(p) if p.exists() => Ok(Some(lines_keepends(&read_text(p)?).into_iter().filter(|l| !l.starts_with('#')).collect())),
        _ => Ok(None),
    }
}

/// find: the first of DIRS holding a non-empty PREFIX+SUFFIX.
fn find(dirs: &[&Path], prefix: &str, suffix: &str) -> Option<PathBuf> {
    dirs.iter().map(|d| d.join(format!("{prefix}{suffix}"))).find(|p| nonempty(p))
}

/// archive: move PATH into DEST_DIR as NAME (or NAME.TIMESTAMP if that is taken).
fn archive(path: &Path, dest_dir: &Path, name: &str) -> Result<PathBuf> {
    fs::create_dir_all(dest_dir)?;
    let mut dest = dest_dir.join(name);
    if dest.exists() {
        dest = dest_dir.join(format!("{name}.{}", timestamp()));
    }
    move_file(path, &dest)?;
    Ok(dest)
}

/// Run pathfinder on an oatk annotation and a graph; false if it timed out (300 s).
fn run_pathfinder(organelle: &str, annot: &Path, out: &Path, gfa: &Path) -> Result<bool> {
    let exe = which("pathfinder").unwrap_or_else(|| PathBuf::from(PATHFINDER_DEFAULT));
    let mut child = Command::new(&exe)
        .arg(if organelle == "pltd" { "-p" } else { "-m" })
        .arg(annot)
        .arg("-o")
        .arg(out)
        .arg(gfa)
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .with_context(|| format!("running {}", exe.display()))?;
    let start = Instant::now();
    loop {
        if child.try_wait()?.is_some() {
            return Ok(true);
        }
        if start.elapsed() > PATHFINDER_TIMEOUT {
            let _ = child.kill();
            let _ = child.wait();
            return Ok(false);
        }
        std::thread::sleep(Duration::from_millis(50));
    }
}

/// What plan_one decides for one species and organelle.
struct Plan {
    species: String,
    organelle: &'static str,
    prefix: String,
    dir: PathBuf,
    current: &'static str,
    action: &'static str,
    reason: String,
    regen_contigs: Option<usize>,
    regen_circular: Option<usize>,
    reproduces: Option<bool>,
    keep: Vec<Record>,
    kept_ids: HashSet<String>,
    regen_bed: Option<PathBuf>,
    kept_bp: Option<i64>,
    dropped_secondary: Option<String>,
    circuit_graph_placed: Option<f64>,
}

/// plan_one (07_restore_pathfinder.py): restore Pathfinder's contigs where re-running it on the
/// untouched graph reproduces oatk's archived ctg.bed exactly and resolves the genome; revert a
/// gfatk circuit below the gate to oatk's archived contigs; else keep.
fn plan_one(species: &str, organelle: &'static str, gfa: &Path, tmp: &Path) -> Result<Plan> {
    let d = gfa.parent().unwrap_or(Path::new("")).to_path_buf();
    let sup = d.join("superseded");
    let gname = name_of(gfa);
    let prefix = gname.strip_suffix(&format!(".{organelle}.gfa")).unwrap_or(&gname).to_string();
    let ctg_fasta_suf = suffix(".ORG.ctg.fasta", organelle);
    let cur = d.join(format!("{prefix}{ctg_fasta_suf}"));
    let cur_is_gfatk = nonempty(&cur) && lines_keepends(&read_text(&cur)?).first().is_some_and(|l| l.contains("resolver=gfatk_resolve"));
    let cur_missing = !nonempty(&cur);
    let mut p = Plan {
        species: species.to_string(),
        organelle,
        prefix: prefix.clone(),
        dir: d.clone(),
        current: if cur_is_gfatk { "gfatk_resolve" } else if cur_missing { "missing" } else { "oatk" },
        action: "not_a_candidate",
        reason: String::new(),
        regen_contigs: None,
        regen_circular: None,
        reproduces: None,
        keep: Vec::new(),
        kept_ids: HashSet::new(),
        regen_bed: None,
        kept_bp: None,
        dropped_secondary: None,
        circuit_graph_placed: None,
    };
    if !(cur_is_gfatk || cur_missing) {
        return Ok(p);
    }
    let keep = |mut p: Plan, reason: &str| {
        p.action = "keep";
        p.reason = reason.to_string();
        Ok(p)
    };
    // oatk's originals: superseded/ first, as reannotate writes the circuit's own calls into the
    // species dir
    let Some(annot) = find(&[&sup, &d], &prefix, &suffix(".annot_ORG.txt", organelle)) else {
        return keep(p, "no_oatk_annotation_to_regenerate_from");
    };
    let orig_bed = find(&[&sup, &d], &prefix, &suffix(".ORG.ctg.bed", organelle));
    let out = tmp.join(format!("{species}.{organelle}"));
    if !run_pathfinder(organelle, &annot, &out, gfa)? {
        return keep(p, "pathfinder_timeout");
    }
    let regen_fa = PathBuf::from(format!("{}.{organelle}.ctg.fasta", out.display()));
    let regen_bed = PathBuf::from(format!("{}.{organelle}.ctg.bed", out.display()));
    let recs = if nonempty(&regen_fa) { read_records(&regen_fa)? } else { Vec::new() };
    let circles: Vec<&Record> = recs.iter().filter(|r| header_field(&r.0, "circular") == Some("true")).collect();
    let reproduces = orig_bed.is_some() && data_lines(orig_bed.as_deref())? == data_lines(Some(&regen_bed))?;
    p.regen_contigs = Some(recs.len());
    p.regen_circular = Some(circles.len());
    p.reproduces = Some(reproduces);
    // mito: only a fully circular set (a resolved multichromosomal genome)
    let resolved = !circles.is_empty() && (organelle == "pltd" || circles.len() == recs.len());
    if !recs.is_empty() && resolved && reproduces {
        let kept: Vec<Record> = if organelle == "pltd" {
            // the highest-coverage circle (the first of equals, as Python's max)
            let wl = |r: &Record| -> Result<f64> {
                Ok(match header_field(&r.0, "wlength").filter(|v| !v.is_empty()) {
                    Some(v) => crate::pyfmt::pandas_float(v).with_context(|| format!("wlength={v} is not a number"))?,
                    None => 0.0,
                })
            };
            let mut best = circles[0];
            let mut best_w = wl(best)?;
            for &c in &circles[1..] {
                let w = wl(c)?;
                if w > best_w {
                    (best, best_w) = (c, w);
                }
            }
            vec![best.clone()]
        } else {
            recs.clone()
        };
        let kept_ids: HashSet<String> = kept.iter().map(|r| record_id(&r.0)).collect();
        let dropped: Vec<String> = recs
            .iter()
            .filter(|r| !kept_ids.contains(&record_id(&r.0)))
            .map(|r| format!("{}:{}bp", record_id(&r.0), header_field(&r.0, "length").filter(|v| !v.is_empty()).unwrap_or("?")))
            .collect();
        let mut kept_bp = 0i64;
        for r in &kept {
            if let Some(v) = header_field(&r.0, "length").filter(|v| !v.is_empty()) {
                kept_bp += v.trim().parse::<i64>().with_context(|| format!("length={v} is not an integer"))?;
            }
        }
        p.action = "restore";
        p.reason = "pathfinder_reproduces_original".into();
        p.keep = kept;
        p.kept_ids = kept_ids;
        p.regen_bed = Some(regen_bed);
        p.kept_bp = Some(kept_bp);
        p.dropped_secondary = Some(dropped.join(","));
        return Ok(p);
    }
    if cur_is_gfatk {
        let placed = unitig_content_placed(gfa, &cur)?;
        p.circuit_graph_placed = Some(py_round(placed, 3));
        let orig_fa = find(&[&sup], &prefix, &ctg_fasta_suf);
        let g = gate(organelle);
        if placed < g && orig_fa.is_some() {
            p.action = "revert";
            p.reason = format!("circuit_places_<{:.0}%_of_graph", g * 100.0);
            return Ok(p);
        }
        return keep(p, if placed >= g { "circuit_passes_gate" } else { "circuit_below_gate_but_no_original_to_revert_to" });
    }
    keep(p, "pathfinder_gave_no_reproducible_circle")
}

/// apply_one: carry out a restore or revert plan.
fn apply_one(p: &Plan) -> Result<()> {
    let (d, prefix, org) = (&p.dir, &p.prefix, p.organelle);
    let sup = d.join("superseded");
    let ctg_fasta_suf = suffix(".ORG.ctg.fasta", org);
    let cur = d.join(format!("{prefix}{ctg_fasta_suf}"));
    if p.current == "gfatk_resolve" {
        archive(&cur, &sup, &format!("{prefix}.{org}.gfatk_resolve.ctg.fasta"))?;
    } else if cur.exists() {
        // an empty placeholder
        archive(&cur, &sup, &format!("{prefix}{ctg_fasta_suf}.empty"))?;
    }
    // oatk's own files come back out of superseded/; reannotate left the circuit's gene calls as
    // the live ctg.bed (archived with the circuit) and a copy of oatk's annotation (left alone)
    let mut keys = vec![("ctg_bed", ".ORG.ctg.bed"), ("bed", ".ORG.bed"), ("annot", ".annot_ORG.txt")];
    if p.action == "revert" {
        keys.push(("ctg_fasta", ".ORG.ctg.fasta"));
    }
    for (key, pattern) in keys {
        let name = format!("{prefix}{}", suffix(pattern, org));
        let (src, dst) = (sup.join(&name), d.join(&name));
        if !src.exists() {
            continue;
        }
        if dst.exists() {
            if key != "ctg_bed" || p.current != "gfatk_resolve" {
                continue;
            }
            archive(&dst, &sup, &format!("{prefix}.{org}.gfatk_resolve.ctg.bed"))?;
        }
        move_file(&src, &dst)?;
    }
    if p.action == "restore" {
        let mut s = String::new();
        for (header, seq) in &p.keep {
            s += header;
            seq.iter().for_each(|l| s += l);
        }
        fs::write(&cur, s).with_context(|| format!("writing {}", cur.display()))?;
        // the ctg.bed restricted to the kept contigs (identical to oatk's otherwise)
        let regen_bed = p.regen_bed.as_ref().expect("a restore plan has its regenerated bed");
        let bed: String = lines_keepends(&read_text(regen_bed)?)
            .into_iter()
            .filter(|l| l.starts_with('#') || p.kept_ids.contains(l.split('\t').next().unwrap_or("")))
            .collect();
        let out = d.join(format!("{prefix}{}", suffix(".ORG.ctg.bed", org)));
        fs::write(&out, bed).with_context(|| format!("writing {}", out.display()))?;
    }
    Ok(())
}

/// Python's str() of a plan's column.
fn plan_cell(p: &Plan, col: &str) -> String {
    let py_bool = |b: bool| if b { "True" } else { "False" }.to_string();
    match col {
        "species" => p.species.clone(),
        "organelle" => p.organelle.to_string(),
        "current" => p.current.to_string(),
        "action" => p.action.to_string(),
        "reason" => p.reason.clone(),
        "regen_contigs" => p.regen_contigs.map_or(String::new(), |n| n.to_string()),
        "regen_circular" => p.regen_circular.map_or(String::new(), |n| n.to_string()),
        "reproduces_original" => p.reproduces.map_or(String::new(), py_bool),
        "kept_bp" => p.kept_bp.map_or(String::new(), |n| n.to_string()),
        "dropped_secondary" => p.dropped_secondary.clone().unwrap_or_default(),
        "circuit_graph_placed" => p.circuit_graph_placed.map_or(String::new(), repr),
        _ => unreachable!("not a restore column: {col}"),
    }
}

/// 07_restore_pathfinder.py: the plan for every species whose contig FASTA is missing or a gfatk
/// circuit, on stdout; with `apply`, carried out and logged to meta/promotion_log_TIMESTAMP.tsv.
pub fn restore(root: &Path, organelles: &[&'static str], filter: Option<&HashSet<String>>, apply: bool) -> Result<()> {
    let tmp = TempDir::new("restore")?;
    let mut plans = Vec::new();
    for &o in organelles {
        for (name, f) in species::discover_dirs(root, o, filter)? {
            let Some(gfa) = f.and_then(|f| f.gfa) else { continue };
            let p = plan_one(&name, o, &gfa, &tmp.0)?;
            if p.action == "not_a_candidate" {
                continue;
            }
            if apply && matches!(p.action, "restore" | "revert") {
                apply_one(&p)?;
            }
            eprintln!("[{}] {name}.{o}: {} ({})", if apply { "apply" } else { "plan" }, p.action, p.reason);
            plans.push(p);
        }
    }
    let mut table = RESTORE_COLS.join("\t") + "\n";
    for p in &plans {
        table += &RESTORE_COLS.iter().map(|c| plan_cell(p, c)).collect::<Vec<_>>().join("\t");
        table.push('\n');
    }
    if apply {
        let log = root.join("meta").join(format!("promotion_log_{}.tsv", timestamp()));
        fs::write(&log, &table).with_context(|| format!("writing {}", log.display()))?;
        eprintln!("[info] restore_pathfinder: log -> {}", log.display());
    }
    print!("{table}");
    let mut counts: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    for p in &plans {
        *counts.entry((p.organelle, p.action)).or_default() += 1;
    }
    let counts: Vec<String> = counts.iter().map(|((o, a), n)| format!("('{o}', '{a}'): {n}")).collect();
    eprintln!(
        "[info] restore_pathfinder: {{{}}}{}",
        counts.join(", "),
        if apply { "" } else { " (dry run - nothing changed)" }
    );
    Ok(())
}

/// One promotion log row.
fn log_row(species: &str, organelle: &str, promoted: bool, reason: &str, n: i64, total_bp: Option<i64>) -> Vec<V> {
    vec![
        V::str(species),
        V::str(organelle),
        V::Bool(promoted),
        V::str(reason),
        V::Int(n),
        V::opt_int(total_bp),
        if promoted { V::str("not_yet_annotated") } else { V::Na },
        V::Na,
    ]
}

/// 05_promote_resolve.py: for each gfatk resolve FASTA with circuits, replace the species' contig
/// FASTA with the circuits where it has none (or only unjoined pieces), Pathfinder can't restore
/// the genome, and the circuits place enough of the graph; logged to
/// meta/promotion_log_TIMESTAMP.tsv unless a dry run.
pub fn promote(root: &Path, organelles: &[&'static str], resolve_dir: Option<&Path>, dry_run: bool) -> Result<()> {
    let resolve_dir = resolve_dir.map_or_else(|| root.join("analysis/linearize/results/resolve"), Path::to_path_buf);
    let mut rows: Vec<Vec<V>> = Vec::new();
    let mut any_archived = false;
    for &o in organelles {
        let data_root = root.join("data").join(data_dir(o));
        let org_dir = resolve_dir.join(o);
        if !org_dir.is_dir() {
            continue;
        }
        let mut fastas = glob_suffix(&org_dir, ".resolve.fasta");
        fastas.sort();
        for fasta in fastas {
            let fname = name_of(&fasta);
            let species = fname.strip_suffix(".resolve.fasta").unwrap_or(&fname).to_string();
            let circuits = parse_circuits(&fasta)?;
            if circuits.is_empty() {
                rows.push(log_row(&species, o, false, "no_circuit_resolved", 0, None));
                continue;
            }
            let n = circuits.len() as i64;
            let total_bp: i64 = circuits.iter().map(|c| c.bp).sum();
            let species_dir = data_root.join(&species);
            let gfa_suffix = format!(".{o}.gfa");
            let gfas = if species_dir.is_dir() { glob_suffix(&species_dir, &gfa_suffix) } else { Vec::new() };
            let Some(gfa) = gfas.first() else {
                rows.push(log_row(&species, o, false, "no_existing_gfa_to_pair_with", n, Some(total_bp)));
                continue;
            };
            let gname = name_of(gfa);
            let prefix = gname.strip_suffix(&gfa_suffix).unwrap_or(&gname).to_string();
            let ctg_fasta = species_dir.join(format!("{prefix}{}", suffix(".ORG.ctg.fasta", o)));
            if nonempty(&ctg_fasta) {
                let text = read_text(&ctg_fasta)?;
                let headers: Vec<&str> = py_lines(&text).into_iter().filter(|l| l.starts_with('>')).collect();
                let Some(first) = headers.first() else { bail!("{}: no FASTA header", ctg_fasta.display()) };
                let skip = if first.contains("resolver=gfatk_resolve") {
                    // re-archiving would overwrite oatk's original in superseded/
                    Some("already_promoted")
                } else if headers.iter().any(|h| h.contains("circular=true") || !NV1_RE.is_match(h)) {
                    Some("resolved_genome_present")
                } else {
                    None
                };
                if let Some(reason) = skip {
                    rows.push(log_row(&species, o, false, reason, n, Some(total_bp)));
                    continue;
                }
            }
            let (regen, placed) = {
                let tmp = TempDir::new("promote")?;
                let regen = plan_one(&species, o, gfa, &tmp.0)?;
                let circuit_fa = tmp.0.join("circuits.fasta");
                let s: String = circuits.iter().enumerate().map(|(i, c)| format!(">c{i}\n{}\n", c.seq)).collect();
                fs::write(&circuit_fa, s)?;
                (regen, unitig_content_placed(gfa, &circuit_fa)?)
            };
            if regen.action == "restore" {
                rows.push(log_row(&species, o, false, "pathfinder_genome_recoverable_run_07", n, Some(total_bp)));
                continue;
            }
            if placed < gate(o) {
                let reason = format!("circuit_places_{:.0}%_of_graph", placed * 100.0);
                rows.push(log_row(&species, o, false, &reason, n, Some(total_bp)));
                continue;
            }
            let mut row = log_row(&species, o, true, "circuit_resolved", n, Some(total_bp));
            if !dry_run {
                let archived = archive_old_files(&species_dir, &prefix, o)?;
                write_promoted_fasta(&ctg_fasta, &circuits, resolve_version(&fasta)?.as_deref())?;
                // str() of the Python list
                row[7] = V::Str(format!("[{}]", archived.iter().map(|k| format!("'{k}'")).collect::<Vec<_>>().join(", ")));
            }
            any_archived = true;
            rows.push(row);
        }
    }
    let log_path = root.join("meta").join(format!("promotion_log_{}.tsv", timestamp()));
    if !dry_run {
        // pandas makes a column of a key only some rows have; an empty frame has no columns
        let text = if rows.is_empty() {
            "\n".to_string()
        } else {
            let ncols = if any_archived { 8 } else { 7 };
            let mut t = Table::new(&LOG_COLS[..ncols]);
            t.rows = rows.iter().map(|r| r[..ncols].to_vec()).collect();
            t.to_csv(false)
        };
        fs::write(&log_path, text).with_context(|| format!("writing {}", log_path.display()))?;
    }
    let n_promoted = rows.iter().filter(|r| matches!(r[2], V::Bool(true))).count();
    if rows.is_empty() {
        eprintln!("no resolve outputs found");
    } else {
        let mut by: BTreeMap<(String, bool, String), usize> = BTreeMap::new();
        for r in &rows {
            let text = |v: &V| v.as_str().unwrap_or("").to_string();
            *by.entry((text(&r[1]), matches!(r[2], V::Bool(true)), text(&r[3]))).or_default() += 1;
        }
        eprintln!("organelle\tpromoted\treason\tn");
        for ((o, p, reason), k) in by {
            eprintln!("{o}\t{}\t{reason}\t{k}", if p { "True" } else { "False" });
        }
    }
    eprintln!(
        "[info] {}promoted={n_promoted}/{} -> {}",
        if dry_run { "(dry run) " } else { "" },
        rows.len(),
        log_path.display()
    );
    Ok(())
}

/// A walk step: (segment, orientation).
type Step = (String, String);

fn parse_path_string(path: &str) -> Result<Vec<Step>> {
    path.split(',')
        .map(|tok| match tok.char_indices().next_back() {
            Some((at, _)) => Ok((tok[..at].to_string(), tok[at..].to_string())),
            None => bail!("an empty step in path={path}"),
        })
        .collect()
}

fn flip(o: &str) -> Result<&'static str> {
    match o {
        "+" => Ok("-"),
        "-" => Ok("+"),
        _ => bail!("orientation {o:?} is neither + nor -"),
    }
}

/// circuit_paths_from_headers: each promoted contig's walk from its header, or none if any
/// header lacks one (made with a gfatk before 0.6).
fn circuit_paths_from_headers(ctg_fasta: &Path) -> Result<Vec<(String, Vec<Step>)>> {
    let mut paths: Vec<(String, Vec<Step>)> = Vec::new();
    for line in py_lines(&read_text(ctg_fasta)?) {
        if !line.starts_with('>') {
            continue;
        }
        let Some(m) = HEADER_PATH_RE.captures(line) else { return Ok(Vec::new()) };
        let (name, walk) = (record_id(line), parse_path_string(&m[1])?);
        match paths.iter_mut().find(|(n, _)| *n == name) {
            Some(slot) => slot.1 = walk,
            None => paths.push((name, walk)),
        }
    }
    Ok(paths)
}

/// circuit_paths_from_log: the walks from gfatk resolve's log, named as promote numbers them.
fn circuit_paths_from_log(log: &Path) -> Result<Vec<(String, Vec<Step>)>> {
    let mut by_circuit: BTreeMap<u64, Vec<Step>> = BTreeMap::new();
    for line in py_lines(&read_text(log)?) {
        if let Some(m) = CIRCUIT_LOG_RE.captures(line) {
            by_circuit.insert(m[1].parse()?, parse_path_string(&m[4])?);
        }
    }
    Ok(by_circuit.into_values().enumerate().map(|(i, w)| (format!("ctg{:06}c", i + 1), w)).collect())
}

type Overlaps = std::collections::HashMap<(String, String, String, String), i64>;

/// parse_gfa (06's own): segment lengths and the M-only link overlaps, both ways round.
fn parse_gfa(gfa: &Path) -> Result<(std::collections::HashMap<String, i64>, Overlaps)> {
    let (mut seg_len, mut overlaps) = (std::collections::HashMap::new(), Overlaps::new());
    let text = read_text(gfa)?;
    let field = |f: &[&str], i: usize| f.get(i).map(|s| s.to_string()).with_context(|| format!("{}: a line with too few fields", gfa.display()));
    for line in py_lines(&text) {
        let f: Vec<&str> = line.split('\t').collect();
        if line.starts_with("S\t") {
            seg_len.insert(field(&f, 1)?, field(&f, 2)?.chars().count() as i64);
        } else if line.starts_with("L\t") {
            let (a, ao, b, bo, cigar) = (field(&f, 1)?, field(&f, 2)?, field(&f, 3)?, field(&f, 4)?, field(&f, 5)?);
            let Some(m) = M_CIGAR_RE.captures(&cigar) else { continue };
            let ov: i64 = m[1].parse()?;
            let (fb, fa) = (flip(&bo)?.to_string(), flip(&ao)?.to_string());
            overlaps.insert((a.clone(), ao, b.clone(), bo), ov);
            overlaps.insert((b, fb, a, fa), ov);
        }
    }
    Ok((seg_len, overlaps))
}

/// A raw nhmmscan hit: gene, unitig, ali from, ali to, strand, score.
type Hit = (String, String, i64, i64, String, f64);

fn parse_raw_hits(annot: &Path) -> Result<Vec<Hit>> {
    let mut hits = Vec::new();
    for line in py_lines(&read_text(annot)?) {
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() < 14 {
            continue;
        }
        let int = |s: &str| s.parse::<i64>().with_context(|| format!("{}: {s:?} is not an integer", annot.display()));
        let score = crate::pyfmt::pandas_float(f[13]).with_context(|| format!("{}: {:?} is not a number", annot.display(), f[13]))?;
        hits.push((f[0].to_string(), f[2].to_string(), int(f[6])?, int(f[7])?, f[11].to_string(), score));
    }
    Ok(hits)
}

/// A reannotated ctg.bed row: (seq_name, align_from, align_to, gene, score, strand).
type BedRow = (String, i64, i64, String, i64, String);

/// transform_circuit: each raw hit on a unitig of the circular walk, moved to its place on the
/// contig (oatk's origin: the closing overlap trimmed off the start); None if a junction's
/// overlap is unknown. Hits across the origin are left out.
fn transform_circuit(name: &str, walk: &[Step], seg_len: &std::collections::HashMap<String, i64>, ov: &Overlaps, hits: &[Hit]) -> Result<Option<Vec<BedRow>>> {
    let len_of = |s: &str| seg_len.get(s).copied().with_context(|| format!("segment {s} of a circuit is not in the graph"));
    let mut offsets = Vec::with_capacity(walk.len());
    let mut cur = 0i64;
    for (i, (seg, orient)) in walk.iter().enumerate() {
        offsets.push((seg, orient, cur));
        cur += len_of(seg)?;
        let (ns, no) = &walk[(i + 1) % walk.len()];
        let Some(&o) = ov.get(&(seg.clone(), orient.clone(), ns.clone(), no.clone())) else { return Ok(None) };
        if i < walk.len() - 1 {
            cur -= o;
        }
    }
    let (last, first) = (&walk[walk.len() - 1], &walk[0]);
    let Some(&rotation) = ov.get(&(last.0.clone(), last.1.clone(), first.0.clone(), first.1.clone())) else { return Ok(None) };
    let (last_seg, _, last_off) = offsets[offsets.len() - 1];
    let total = last_off + len_of(last_seg)? - rotation;
    let (mut rows, mut straddling) = (Vec::new(), 0);
    for (seg, orient, off) in &offsets {
        let l = len_of(seg)?;
        for (gene, qseg, alifrom, alito, strand, score) in hits {
            if qseg != *seg {
                continue;
            }
            let (lo, hi) = (*alifrom.min(alito), *alifrom.max(alito));
            let (start, end, s) = if orient.as_str() == "+" { (lo, hi, strand.clone()) } else { (l - hi, l - lo, flip(strand)?.to_string()) };
            let (mut a, mut b) = (off + start - rotation, off + end - rotation);
            if a < 0 && b < 0 {
                a += total;
                b += total;
            } else if a < 0 || b < 0 {
                straddling += 1;
                continue;
            }
            // round(min(score, 1000)): Python's round, half to even
            let capped = if 1000.0 < *score { 1000.0 } else { *score };
            if !capped.is_finite() {
                bail!("hit score {score} of {gene} can't be rounded");
            }
            rows.push((name.to_string(), a, b, gene.clone(), capped.round_ties_even() as i64, s));
        }
    }
    if straddling > 0 {
        eprintln!("[warn] {straddling} hit(s) straddling the circular origin skipped (can't be expressed as one bed interval)");
    }
    Ok(Some(rows))
}

/// 06_reannotate_promoted.py: a ctg.bed for each species a promotion log lists as promoted, from
/// oatk's archived nhmmscan hits moved onto the circuits (every hit kept: oatk's own inclusion
/// filter is unknown), and oatk's annotation copied back beside it.
pub fn reannotate(root: &Path, promotion_log: &Path, work_dir: Option<&Path>, dry_run: bool) -> Result<()> {
    let work_dir = work_dir.map_or_else(|| root.join("analysis/linearize/work"), Path::to_path_buf);
    let log = Frame::read_tsv(promotion_log)?;
    let promoted: Vec<usize> = (0..log.len()).filter(|&r| matches!(log.get(r, "promoted"), Some("True" | "TRUE" | "true"))).collect();
    let (mut ok, mut no_annot, mut no_log, mut unmodeled) = (0, 0, 0, 0);
    for &r in &promoted {
        let (Some(species), Some(organelle)) = (log.get(r, "species"), log.get(r, "organelle")) else { continue };
        let dir = root.join("data").join(data_dir(organelle)).join(species);
        let sup = dir.join("superseded");
        let gfa_suffix = format!(".{organelle}.gfa");
        let gfa = glob_suffix(&dir, &gfa_suffix).into_iter().next();
        let Some(gfa) = gfa else {
            eprintln!("[warn] {species} ({organelle}): missing gfa/ctg.fasta, skipped");
            continue;
        };
        let gname = name_of(&gfa);
        let prefix = gname.strip_suffix(&gfa_suffix).unwrap_or(&gname).to_string();
        let ctg_fasta = dir.join(format!("{prefix}.{organelle}.ctg.fasta"));
        if !ctg_fasta.exists() {
            eprintln!("[warn] {species} ({organelle}): missing gfa/ctg.fasta, skipped");
            continue;
        }
        let annot = if sup.is_dir() { glob_suffix(&sup, &format!(".annot_{organelle}.txt")).into_iter().next() } else { None };
        let Some(annot) = annot else {
            no_annot += 1;
            eprintln!("[warn] {species} ({organelle}): no archived annot_*.txt (genuinely never annotated), skipped");
            continue;
        };
        let mut paths = circuit_paths_from_headers(&ctg_fasta)?;
        if paths.is_empty() {
            let log_path = work_dir.join(format!("{species}.{organelle}.resolve.log"));
            if !log_path.exists() {
                no_log += 1;
                eprintln!("[warn] {species} ({organelle}): no path in the contig headers and no resolve.log, skipped");
                continue;
            }
            paths = circuit_paths_from_log(&log_path)?;
        }
        let (seg_len, overlaps) = parse_gfa(&gfa)?;
        let hits = parse_raw_hits(&annot)?;
        let mut rows = Vec::new();
        let mut modeled = true;
        for (name, walk) in &paths {
            match transform_circuit(name, walk, &seg_len, &overlaps, &hits)? {
                Some(r) => rows.extend(r),
                None => {
                    modeled = false;
                    break;
                }
            }
        }
        if !modeled {
            unmodeled += 1;
            eprintln!("[warn] {species} ({organelle}): unmodeled junction (non-M CIGAR or missing link), skipped");
            continue;
        }
        if !dry_run {
            rows.sort_by(|a, b| (&a.0, a.1).cmp(&(&b.0, b.1)));
            let mut s = String::from(
                "# reannotated by analysis/linearize/src/06_reannotate_promoted.py, not oatk itself.\n\
                 # Coordinate transform validated at 99.0% row-fidelity against the existing dataset,\n\
                 # but NO inclusion filter applied (unlike oatk's own ctg.bed) - see this script's\n\
                 # docstring. Every row is a real nhmmscan hit at a correctly-transformed position;\n\
                 # some would not have made oatk's own (undocumented) cut.\n\
                 #seq_name\talign_from\talign_to\tgene_name\tscore_capped_at_1000\tstrand\n",
            );
            for (n, a, b, g, sc, st) in &rows {
                s += &format!("{n}\t{a}\t{b}\t{g}\t{sc}\t{st}\n");
            }
            let out = dir.join(format!("{prefix}.{organelle}.ctg.bed"));
            fs::write(&out, s).with_context(|| format!("writing {}", out.display()))?;
            let restored = dir.join(name_of(&annot));
            if !restored.exists() {
                copy_with_times(&annot, &restored)?;
            }
        }
        ok += 1;
    }
    eprintln!(
        "[info] reannotate_promoted: ok={ok} no_annot={no_annot} no_log={no_log} unmodeled={unmodeled} / {} promoted rows",
        promoted.len()
    );
    Ok(())
}

/// shutil.copy2: contents, permissions and times.
fn copy_with_times(src: &Path, dst: &Path) -> Result<()> {
    fs::copy(src, dst).with_context(|| format!("copying {} to {}", src.display(), dst.display()))?;
    let m = fs::metadata(src)?;
    let times = fs::FileTimes::new().set_accessed(m.accessed()?).set_modified(m.modified()?);
    fs::File::options().write(true).open(dst)?.set_times(times)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_circuit_walk_moves_hits_as_the_python_does() {
        // two 100-bp unitigs joined by 10-bp overlaps both ways: a 180-bp circle whose origin
        // sits 10 bp into u1; checked by hand against 06_reannotate_promoted.py's arithmetic
        let seg_len = [("u1".to_string(), 100), ("u2".to_string(), 100)].into_iter().collect();
        let mut ov = Overlaps::new();
        for (a, ao, b, bo) in [("u1", "+", "u2", "-"), ("u2", "-", "u1", "+")] {
            ov.insert((a.into(), ao.into(), b.into(), bo.into()), 10);
            ov.insert((b.into(), flip(bo).unwrap().into(), a.into(), flip(ao).unwrap().into()), 10);
        }
        let walk = parse_path_string("u1+,u2-").unwrap();
        let hits = vec![
            ("rbcL".to_string(), "u1".to_string(), 20, 50, "+".to_string(), 12.5),
            ("psbA".to_string(), "u2".to_string(), 1, 30, "+".to_string(), 13.5),
            ("edge".to_string(), "u1".to_string(), 5, 30, "+".to_string(), 2000.0),
        ];
        let rows = transform_circuit("ctg000001c", &walk, &seg_len, &ov, &hits).unwrap().unwrap();
        assert_eq!(
            rows,
            vec![
                ("ctg000001c".into(), 10, 40, "rbcL".into(), 12, "+".into()),
                ("ctg000001c".into(), 150, 179, "psbA".into(), 14, "-".into()),
            ]
        );
    }
}
