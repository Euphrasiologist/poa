//! Assembly provenance and unitig coordinates for the GFF export (build_gff.py's SeqContext,
//! add_unitig_layer and the headers): each contig's region row, and each feature's place on the
//! raw unitigs of the assembly graph from unitig_coords' map.

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use anyhow::{Context, Result};

use super::attrs;
use crate::frame::Frame;

/// One linear stretch of a unitig placement on a contig (a placement that wraps a circular
/// contig's origin is two segments).
#[derive(Clone, Debug)]
pub struct Segment {
    unitig: String,
    unitig_length: i64,
    strand: String,
    lo: i64,
    hi: i64,
    /// forward-walk offset into the (oriented) unitig at `lo`
    off: i64,
}

/// A contig FASTA's records: (header without '>', sequence), as origin.read_fasta reads them.
pub fn read_fasta(path: &Path) -> Result<Vec<(String, String)>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut out: Vec<(String, String)> = Vec::new();
    for line in text.split_inclusive('\n') {
        let line = line.strip_suffix('\n').unwrap_or(line);
        if let Some(h) = line.strip_prefix('>') {
            out.push((h.to_string(), String::new()));
        } else if let Some(r) = out.last_mut() {
            r.1.push_str(line.trim());
        }
    }
    Ok(out)
}

/// The first whitespace-separated word of a header (Python's `header.split()[0]`).
pub fn first_word(header: &str) -> &str {
    header.split_whitespace().next().unwrap_or("")
}

/// What follows each `key=` in a header that starts a word (a regex's `\bkey=`), in order.
fn after_key<'a>(header: &'a str, key: &'a str) -> impl Iterator<Item = &'a str> + 'a {
    let pat = format!("{key}=");
    header.match_indices(key).filter_map(move |(at, _)| {
        let word_before = header[..at].chars().next_back().is_some_and(|c| c.is_alphanumeric() || c == '_');
        (!word_before && header[at..].starts_with(&pat)).then(|| &header[at + pat.len()..])
    })
}

/// `\bkey=(\S+)`: the first value of `key=` in a header.
pub(crate) fn header_value<'a>(header: &'a str, key: &'a str) -> Option<&'a str> {
    after_key(header, key).map(|rest| rest.split(char::is_whitespace).next().unwrap_or("")).find(|v| !v.is_empty())
}

/// `\bcircular=(true|false)`: the first `circular=` followed by true or false decides.
pub(crate) fn header_circular(header: &str) -> bool {
    after_key(header, "circular").find(|r| r.starts_with("true") || r.starts_with("false")).is_some_and(|r| r.starts_with("true"))
}

#[derive(Default, Debug)]
pub struct SeqContext {
    /// contig names in FASTA order
    pub names: Vec<String>,
    pub lengths: HashMap<String, i64>,
    resolver: HashMap<String, String>,
    resolver_version: HashMap<String, String>,
    pub circular: HashMap<String, bool>,
    /// by contig, sorted
    segments: HashMap<String, Vec<Segment>>,
    /// a disjoint partition of each contig's placements
    tiles: HashMap<String, Vec<Segment>>,
    unitig_lengths: HashMap<String, i64>,
    unitig_copies: HashMap<String, usize>,
}

/// Integer cell: as pandas reads it (an integer column, or a float one where values are
/// missing), then `int()`.
fn int_cell(t: &Frame, r: usize, col: &str) -> Option<i64> {
    let s = t.get(r, col)?;
    s.parse::<i64>().ok().or_else(|| s.parse::<f64>().ok().filter(|x| x.is_finite()).map(|x| x.trunc() as i64))
}

/// load_seq_context: the contigs' lengths, resolver and circularity from the FASTA's headers,
/// and the unitig placements of `map_path` if there is one.
pub fn load_seq_context(records: &[(String, String)], map_path: &Path) -> Result<SeqContext> {
    let mut ctx = SeqContext::default();
    for (header, seq) in records {
        let name = first_word(header).to_string();
        if !ctx.lengths.contains_key(&name) {
            ctx.names.push(name.clone());
        }
        ctx.lengths.insert(name.clone(), seq.len() as i64);
        let resolver = header_value(header, "resolver").map(str::to_string).unwrap_or_else(|| {
            if header.contains("path=") { "oatk_pathfinder" } else { "unknown" }.to_string()
        });
        ctx.resolver.insert(name.clone(), resolver);
        if let Some(v) = header_value(header, "gfatk_version") {
            ctx.resolver_version.insert(name.clone(), v.to_string());
        }
        ctx.circular.insert(name, header_circular(header));
    }
    if !map_path.exists() {
        return Ok(ctx);
    }
    let map = Frame::read_tsv(map_path)?;
    for r in 0..map.len() {
        let Some(ctg) = map.get(r, "ctg_seqid") else { continue };
        let clen = ctx.lengths.get(ctg).copied().unwrap_or(0);
        if clen == 0 {
            continue;
        }
        // a trimmed seqmatch hit (near-identical repeat variant) only verifies its middle
        let trim = int_cell(&map, r, "match_trim").unwrap_or(0);
        let (mut a, mut b) = (int_cell(&map, r, "ctg_start").unwrap_or(0) + trim, int_cell(&map, r, "ctg_end").unwrap_or(0) - trim);
        let unitig = map.get(r, "unitig").unwrap_or("").to_string();
        let ulen = int_cell(&map, r, "unitig_length").unwrap_or(0);
        let strand = map.get(r, "strand").unwrap_or("").to_string();
        let off = trim;
        if a >= clen {
            // the verified core starts past the origin
            a -= clen;
            b -= clen;
        }
        let segs = ctx.segments.entry(ctg.to_string()).or_default();
        segs.push(Segment { unitig: unitig.clone(), unitig_length: ulen, strand: strand.clone(), lo: a, hi: b.min(clen), off });
        if b > clen {
            // wraps the origin (see unitig_coords/unitig_map.py)
            segs.push(Segment { unitig: unitig.clone(), unitig_length: ulen, strand, lo: 0, hi: b - clen, off: off + clen - a });
        }
        ctx.unitig_lengths.insert(unitig.clone(), ulen);
        *ctx.unitig_copies.entry(unitig).or_insert(0) += 1;
    }
    // adjacent placements overlap by their GFA link; tiles hand each overlap to the earlier
    // placement so a split feature's pieces never double-count bases
    for (ctg, segs) in ctx.segments.iter_mut() {
        segs.sort_by_key(|s| (s.lo, s.hi));
        let (mut tiles, mut covered_to) = (Vec::new(), 0);
        for s in segs.iter() {
            let lo = s.lo.max(covered_to);
            if lo < s.hi {
                tiles.push(Segment { lo, off: s.off + (lo - s.lo), ..s.clone() });
                covered_to = s.hi;
            }
        }
        ctx.tiles.insert(ctg.clone(), tiles);
    }
    // a feature across a circular contig's origin ends past its length, and the exons after the
    // origin lie wholly past it: a second lap of the placements, one length on, places them
    let lap = |g: &Segment, n: i64| Segment { lo: g.lo + n, hi: g.hi + n, ..g.clone() };
    let ctgs: Vec<String> = ctx.segments.keys().cloned().collect();
    for ctg in ctgs {
        let n = ctx.lengths[&ctg];
        if ctx.circular.get(&ctg) == Some(&true) {
            let more: Vec<Segment> = ctx.segments[&ctg].iter().map(|g| lap(g, n)).collect();
            ctx.segments.get_mut(&ctg).unwrap().extend(more);
            let more: Vec<Segment> = ctx.tiles[&ctg].iter().map(|g| lap(g, n)).collect();
            ctx.tiles.get_mut(&ctg).unwrap().extend(more);
        }
    }
    Ok(ctx)
}

/// to_unitig: contig [s, e) inside `seg` -> (unitig start, unitig end, strand), 0-based
/// half-open on the unitig's own forward sequence.
fn to_unitig(seg: &Segment, s: i64, e: i64, strand: &str) -> (i64, i64, String) {
    let o_s = seg.off + (s - seg.lo);
    let o_e = o_s + (e - s);
    if seg.strand == "+" {
        return (o_s, o_e, strand.to_string());
    }
    let flip = match strand {
        "+" => "-",
        "-" => "+",
        "." => ".",
        other => panic!("no strand {other:?} (build_gff.FLIP_STRAND)"),
    };
    (seg.unitig_length - o_e, seg.unitig_length - o_s, flip.to_string())
}

/// locate: (the containing segment, or none and the tiles the feature crosses in contig order).
/// A containing segment clear of every other placement (its core) is preferred over one where
/// the feature sits inside a link overlap.
fn locate<'a>(ctx: &'a SeqContext, ctg: &str, s: i64, e: i64) -> (Option<&'a Segment>, Vec<&'a Segment>) {
    let segs = ctx.segments.get(ctg).map(Vec::as_slice).unwrap_or(&[]);
    let containing: Vec<usize> = (0..segs.len()).filter(|&i| segs[i].lo <= s && e <= segs[i].hi).collect();
    if let Some(&first) = containing.first() {
        let in_core = |g: usize| !(0..segs.len()).any(|o| o != g && segs[o].lo < e && s < segs[o].hi);
        let pick = containing.iter().copied().find(|&g| in_core(g)).unwrap_or(first);
        return (Some(&segs[pick]), Vec::new());
    }
    let tiles = ctx.tiles.get(ctg).map(Vec::as_slice).unwrap_or(&[]);
    (None, tiles.iter().filter(|t| t.lo < e && s < t.hi).collect())
}

/// add_unitig_layer: (the contig-level lines with unitig attributes added, the unitig-level
/// lines).
pub fn add_unitig_layer(lines: &[String], ctx: &SeqContext) -> (Vec<String>, Vec<String>) {
    let (mut ctg_out, mut unitig_out) = (Vec::new(), Vec::new());
    for line in lines {
        let mut f: Vec<String> = line.split('\t').map(str::to_string).collect();
        let ctg = f[0].clone();
        let (s, e, strand) = (f[3].parse::<i64>().unwrap() - 1, f[4].parse::<i64>().unwrap(), f[6].clone());
        if !ctx.segments.contains_key(&ctg) {
            ctg_out.push(line.clone());
            continue;
        }
        match locate(ctx, &ctg, s, e) {
            (Some(seg), _) => {
                let (us, ue, ustrand) = to_unitig(seg, s, e, &strand);
                f[8] += &format!(";unitig_loc={}:{}-{ue}:{ustrand}", seg.unitig, us + 1);
                unitig_out.push([seg.unitig.as_str(), &f[1], &f[2], &(us + 1).to_string(), &ue.to_string(), &f[5], &ustrand, &f[7], &f[8]].join("\t"));
            }
            (None, crossed) => {
                let names: Vec<&str> = crossed.iter().map(|t| t.unitig.as_str()).collect();
                f[8] += &format!(";unitig_span={}", if names.is_empty() { "unplaced".to_string() } else { names.join(",") });
                for t in crossed {
                    let (ps, pe) = (s.max(t.lo), e.min(t.hi));
                    let (us, ue, ustrand) = to_unitig(t, ps, pe, &strand);
                    let mut phase = f[7].clone();
                    if f[2] == "CDS" && phase != "." {
                        // bases of this CDS upstream of the piece, in transcript direction
                        let k = if strand != "-" { ps - s } else { e - pe } - phase.parse::<i64>().unwrap();
                        phase = ((3 - k.rem_euclid(3)) % 3).to_string();
                    }
                    let attrs = format!("{};unitig_split={ctg}:{}-{pe}", f[8], ps + 1);
                    unitig_out.push([t.unitig.as_str(), &f[1], &f[2], &(us + 1).to_string(), &ue.to_string(), &f[5], &ustrand, &phase, &attrs].join("\t"));
                }
            }
        }
        ctg_out.push(f.join("\t"));
    }
    (ctg_out, unitig_out)
}

/// load_linearisation_notes: species -> embedded low-depth fraction, for the mito graphs that
/// qc_basic_stats/low_depth_paths.py flags.
pub fn load_linearisation_notes(path: &Path) -> Result<HashMap<String, f64>> {
    let mut out = HashMap::new();
    if !path.exists() {
        return Ok(out);
    }
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut lines = text.lines();
    let cols: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let at = |c: &str| cols.iter().position(|x| *x == c);
    let (Some(sp), Some(frac)) = (at("species"), at("embedded_low_frac")) else { return Ok(out) };
    let flagged = at("flagged");
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        if flagged.and_then(|i| f.get(i)) == Some(&"True") {
            let x = f.get(frac).and_then(|x| x.trim().parse::<f64>().ok()).context("low_depth_paths.tsv: embedded_low_frac")?;
            out.insert(f.get(sp).copied().unwrap_or("").to_string(), x);
        }
    }
    Ok(out)
}

fn linearisation_comment(frac: f64) -> String {
    format!(
        "# linearisation uncertain: {:.0}% of the mito assembly graph is low-depth side paths \
         (analysis/qc_basic_stats/results/low_depth_paths.tsv) - the contig sequence is one possible \
         reading of the graph; prefer the unitig-level annotation (results/unitig/)",
        frac * 100.0
    )
}

/// ctg_header: the contigs' sequence-region pragmas and region rows.
pub fn ctg_header(ctx: &SeqContext, seqids: &[String], low_frac: Option<f64>) -> (Vec<String>, Vec<String>) {
    let mut pragmas: Vec<String> = seqids.iter().map(|c| format!("##sequence-region {c} 1 {}", ctx.lengths[c])).collect();
    if let Some(f) = low_frac {
        pragmas.push(linearisation_comment(f));
    }
    let regions = seqids
        .iter()
        .map(|c| {
            let mut a = vec![
                ("ID", Some(format!("region-{c}"))),
                ("resolver", Some(ctx.resolver[c].clone())),
                ("resolver_version", ctx.resolver_version.get(c).cloned()),
                ("Is_circular", ctx.circular[c].then(|| "true".to_string())),
            ];
            if let Some(f) = low_frac {
                a.push(("linearisation", Some("uncertain".into())));
                a.push(("linearisation_reason", Some("low_depth_side_paths".into())));
                a.push(("graph_low_depth_frac", Some(format!("{f:.3}"))));
            }
            [c.as_str(), "gff_export", "region", "1", &ctx.lengths[c].to_string(), ".", "+", ".", &attrs(&a)].join("\t")
        })
        .collect();
    (pragmas, regions)
}

/// The unitigs of unitig-level lines, by name length then name.
pub fn unitigs_of(lines: &[String]) -> Vec<String> {
    let mut u: Vec<String> = lines.iter().map(|l| l.split('\t').next().unwrap().to_string()).collect();
    u.sort_by(|a, b| (a.len(), a).cmp(&(b.len(), b)));
    u.dedup();
    u
}

/// unitig_header: the unitigs' sequence-region pragmas and region rows.
pub fn unitig_header(ctx: &SeqContext, unitigs: &[String], low_frac: Option<f64>) -> (Vec<String>, Vec<String>) {
    let mut pragmas: Vec<String> = unitigs.iter().map(|u| format!("##sequence-region {u} 1 {}", ctx.unitig_lengths[u])).collect();
    if let Some(f) = low_frac {
        pragmas.push(linearisation_comment(f));
    }
    let regions = unitigs
        .iter()
        .map(|u| {
            let a = [("ID", Some(format!("region-{u}"))), ("n_ctg_copies", Some(ctx.unitig_copies[u].to_string()))];
            [u.as_str(), "gff_export", "region", "1", &ctx.unitig_lengths[u].to_string(), ".", "+", ".", &attrs(&a)].join("\t")
        })
        .collect();
    (pragmas, regions)
}

/// assemble: GFF3 text with each seqid's region row leading its features (by start; features on
/// a seqid with no region row last, by seqid).
pub fn assemble(pragmas: &[String], regions: &[String], features: &[String]) -> String {
    let mut by_seqid: HashMap<&str, Vec<&String>> = HashMap::new();
    for line in features {
        by_seqid.entry(line.split('\t').next().unwrap()).or_default().push(line);
    }
    let mut body: Vec<&str> = Vec::new();
    for region in regions {
        body.push(region);
        if let Some(mut f) = by_seqid.remove(region.split('\t').next().unwrap()) {
            f.sort_by_key(|l| start_of(l));
            body.extend(f.iter().map(|s| s.as_str()));
        }
    }
    let mut rest: Vec<&str> = by_seqid.keys().copied().collect();
    rest.sort();
    for k in rest {
        body.extend(by_seqid[k].iter().map(|s| s.as_str()));
    }
    let mut out = String::from("##gff-version 3\n");
    for l in pragmas.iter().map(String::as_str).chain(body) {
        out.push_str(l);
        out.push('\n');
    }
    out
}

/// A GFF line's start (column 4).
pub fn start_of(line: &str) -> i64 {
    line.split('\t').nth(3).and_then(|s| s.parse().ok()).unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_words_as_the_python_regexes() {
        // RESOLVER_RE = \bresolver=(\S+), CIRCULAR_RE = \bcircular=(true|false), re.search
        let h = "ctg1 len=100 resolver=gfatk_resolve gfatk_version=0.7.0 circular=true";
        assert_eq!(header_value(h, "resolver"), Some("gfatk_resolve"));
        assert_eq!(header_value(h, "gfatk_version"), Some("0.7.0"));
        assert!(header_circular(h));
        // `is_circular=` is not a word start; the first true/false after a word-start key decides
        assert!(!header_circular("c is_circular=true"));
        assert!(!header_circular("c circular=yes circular=false circular=true"));
        assert!(header_circular("c circular=maybe circular=truer"));
        assert_eq!(header_value("c myresolver=x resolver=", "resolver"), None);
    }

    #[test]
    fn placements_wrap_and_tile() {
        let dir = std::env::temp_dir().join(format!("poa-unitig-test-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let map = dir.join("m.tsv");
        // u1 on 0-60, u2 on 50-120 wrapping the 100 bp circular contig's origin by 20
        fs::write(&map, "ctg_seqid\tctg_start\tctg_end\tunitig\tunitig_length\tstrand\tmatch_trim\nc\t0\t60\tu1\t60\t+\t0\nc\t50\t120\tu2\t70\t-\t0\n").unwrap();
        let ctx = load_seq_context(&[("c circular=true".into(), "A".repeat(100))], &map).unwrap();
        fs::remove_dir_all(&dir).unwrap();
        // expected values from build_gff.load_seq_context / add_unitig_layer (golden source)
        let segs: Vec<(i64, i64, i64)> = ctx.segments["c"].iter().map(|s| (s.lo, s.hi, s.off)).collect();
        // sorted, then a second lap one length on (offsets kept)
        assert_eq!(segs, [(0, 20, 50), (0, 60, 0), (50, 100, 0), (100, 120, 50), (100, 160, 0), (150, 200, 0)]);
        let tiles: Vec<(i64, i64)> = ctx.tiles["c"].iter().map(|s| (s.lo, s.hi)).collect();
        assert_eq!(tiles, [(0, 20), (20, 60), (60, 100), (100, 120), (120, 160), (160, 200)]);
        let layer = |l: &str| add_unitig_layer(&[l.to_string()], &ctx);
        // inside u1 alone
        let (ctg, unitig) = layer("c\tgff_export\tgene\t11\t30\t.\t+\t.\tID=g");
        assert_eq!(ctg, ["c\tgff_export\tgene\t11\t30\t.\t+\t.\tID=g;unitig_loc=u1:11-30:+"]);
        assert_eq!(unitig, ["u1\tgff_export\tgene\t11\t30\t.\t+\t.\tID=g;unitig_loc=u1:11-30:+"]);
        // inside the reverse-placed u2: the strand flips
        let (ctg, unitig) = layer("c\tgff_export\tCDS\t56\t70\t.\t+\t0\tID=x");
        assert_eq!(ctg, ["c\tgff_export\tCDS\t56\t70\t.\t+\t0\tID=x;unitig_loc=u2:51-65:-"]);
        assert_eq!(unitig, ["u2\tgff_export\tCDS\t51\t65\t.\t-\t0\tID=x;unitig_loc=u2:51-65:-"]);
        // across the u1/u2 junction: split, CDS phase recomputed per piece
        let (ctg, unitig) = layer("c\tgff_export\tCDS\t41\t90\t.\t+\t1\tID=z");
        assert_eq!(ctg, ["c\tgff_export\tCDS\t41\t90\t.\t+\t1\tID=z;unitig_span=u1,u2"]);
        assert_eq!(
            unitig,
            [
                "u1\tgff_export\tCDS\t41\t60\t.\t+\t1\tID=z;unitig_span=u1,u2;unitig_split=c:41-60",
                "u2\tgff_export\tCDS\t31\t60\t.\t-\t2\tID=z;unitig_span=u1,u2;unitig_split=c:61-90"
            ]
        );
        let (_, unitig) = layer("c\tgff_export\tCDS\t41\t90\t.\t-\t2\tID=w");
        assert_eq!(
            unitig,
            [
                "u1\tgff_export\tCDS\t41\t60\t.\t-\t2\tID=w;unitig_span=u1,u2;unitig_split=c:41-60",
                "u2\tgff_export\tCDS\t31\t60\t.\t+\t2\tID=w;unitig_span=u1,u2;unitig_split=c:61-90"
            ]
        );
    }
}
