//! `poa dataset`: the dataset-scale steps of the Python poa's pipeline (qc_basic_stats 01-05 and
//! linearize), run over every species of a data root laid out as
//! ROOT/data/{mito,plastid}/SPECIES/, writing ROOT/analysis/MODULE/{results,work}/ as the Python
//! scripts do. ROOT is --root, else $PLANT_ORGANELLE_DATA_ROOT, else the current directory.

pub mod linear;
pub mod promote;
pub mod qc;
pub mod resolve;
pub mod table;

use std::collections::HashSet;
use std::path::PathBuf;

use anyhow::Result;
use clap::{Args, Subcommand};

use crate::species;

/// What a dataset step runs on.
pub struct Scope {
    /// the data root
    pub root: PathBuf,
    /// mito, pltd or both, in that order
    pub organelles: Vec<&'static str>,
    /// only these species (--species-list), else all
    pub species: Option<HashSet<String>>,
    /// recompute rows that are up to date
    pub force: bool,
}

impl Scope {
    /// ROOT/analysis/qc_basic_stats/results
    pub fn results(&self) -> PathBuf {
        self.root.join("analysis/qc_basic_stats/results")
    }
}

/// The options every step takes.
#[derive(Args, Clone)]
pub struct Common {
    /// The data root: data/{mito,plastid}/SPECIES/ and analysis/ under it (default:
    /// $PLANT_ORGANELLE_DATA_ROOT, else the current directory)
    #[arg(long, value_name = "DIR")]
    root: Option<PathBuf>,
    /// Which organelle(s)
    #[arg(long, default_value = "both", value_parser = ["mito", "pltd", "both"])]
    organelle: String,
    /// Threads (species are processed in parallel)
    #[arg(short, long, default_value_t = 4, value_parser = clap::value_parser!(u32).range(1..))]
    threads: u32,
}

/// The options of the steps that update a table in place.
#[derive(Args, Clone)]
pub struct Incremental {
    #[command(flatten)]
    common: Common,
    /// Only the species named in this file (one per line; # comments)
    #[arg(long, value_name = "FILE")]
    species_list: Option<PathBuf>,
    /// Recompute every species, not just those whose input changed
    #[arg(long)]
    force: bool,
}

#[derive(Subcommand)]
pub enum Cmd {
    /// All five QC steps in order: gfa-stats, contig-stats, gene-matrix, core-genes, qc-summary
    Qc(Incremental),
    /// Per-subgraph graph statistics (gfatk stats) -> results/gfa_stats.tsv
    GfaStats(Incremental),
    /// Per-contig length, nv, circularity and GC% -> results/contig_stats.tsv
    ContigStats(Incremental),
    /// Per-species gene hits from oatk's ctg.bed -> results/gene_matrix_{mito,pltd}.tsv
    GeneMatrix(Incremental),
    /// Gene prevalence across species with a graph -> results/core_genes_{mito,pltd}.tsv
    CoreGenes(Common),
    /// The pass/flag/fail gate per species and organelle -> results/qc_summary.tsv
    QcSummary(Common),
    /// The core-gene and size reference `poa run` scores samples against, from the QC tables
    QcReference(QcRefArgs),
    /// A linear representation of every graph (gfatk linear -e) -> linearize/results/linear/
    Linear(LinearArgs),
    /// The species and organelles for the read-based gfatk resolve tier -> linearize/work/resolve_targets.tsv
    ResolveTargets(TargetArgs),
    /// What gfatk resolve made of each target -> linearize/results/resolve_summary.tsv
    ResolveSummary(SummaryArgs),
    /// Submit one LSF job (resolve-one) per resolve target whose output is missing or stale
    Resolve(ResolveArgs),
    /// Recruit a species' HiFi reads to its graph, align them (GraphAligner) and run gfatk resolve
    ResolveOne(ResolveOneArgs),
    /// Replace missing or unjoined contigs with gfatk resolve circuits that place enough of the graph (changes data/)
    Promote(PromoteArgs),
    /// Gene calls (ctg.bed) for promoted contigs from oatk's archived nhmmscan hits (changes data/)
    Reannotate(ReannotateArgs),
    /// Put back oatk Pathfinder's contigs where they went missing; undo promotions below the gate (dry run unless --apply)
    Restore(RestoreArgs),
}

#[derive(Args)]
pub struct LinearArgs {
    #[command(flatten)]
    inc: Incremental,
    /// Skip (sub)graphs with more nodes than this
    #[arg(long, default_value_t = 20000)]
    node_threshold: usize,
}

#[derive(Args)]
pub struct TargetArgs {
    #[command(flatten)]
    common: Common,
    /// Only species and organelles whose QC status_reasons contain this
    #[arg(long, default_value = "no_resolved_ctg_fasta")]
    qc_reason: String,
    /// Only the species named in this file
    #[arg(long, value_name = "FILE")]
    species_list: Option<PathBuf>,
    /// Where to write the targets (default: ROOT/analysis/linearize/work/resolve_targets.tsv)
    #[arg(long, value_name = "FILE")]
    out: Option<PathBuf>,
}

#[derive(Args)]
pub struct SummaryArgs {
    #[command(flatten)]
    common: Common,
    /// The targets (default: ROOT/analysis/linearize/work/resolve_targets.tsv)
    #[arg(long, value_name = "FILE")]
    targets: Option<PathBuf>,
    /// Where to write the summary (default: ROOT/analysis/linearize/results/resolve_summary.tsv)
    #[arg(long, value_name = "FILE")]
    out: Option<PathBuf>,
}

#[derive(Args)]
pub struct PromoteArgs {
    #[command(flatten)]
    common: Common,
    /// The gfatk resolve outputs, ORGANELLE/SPECIES.resolve.fasta (default: ROOT/analysis/linearize/results/resolve)
    #[arg(long, value_name = "DIR")]
    resolve_dir: Option<PathBuf>,
    /// Report what would be promoted; change nothing and write no log
    #[arg(long)]
    dry_run: bool,
}

#[derive(Args)]
pub struct ReannotateArgs {
    #[command(flatten)]
    common: Common,
    /// The meta/promotion_log_TIMESTAMP.tsv that promote wrote
    #[arg(long, value_name = "FILE")]
    promotion_log: PathBuf,
    /// Where the resolve logs are, for circuits without a path in their headers (default: ROOT/analysis/linearize/work)
    #[arg(long, value_name = "DIR")]
    work_dir: Option<PathBuf>,
    /// Write nothing
    #[arg(long)]
    dry_run: bool,
}

#[derive(Args)]
pub struct RestoreArgs {
    #[command(flatten)]
    common: Common,
    /// Only the species named in this file
    #[arg(long, value_name = "FILE")]
    species_list: Option<PathBuf>,
    /// Carry out the plan (default: print it only)
    #[arg(long)]
    apply: bool,
}

#[derive(Args)]
pub struct QcRefArgs {
    #[command(flatten)]
    common: Common,
    /// Where to write core_genes.tsv and size_reference.tsv (default: ROOT/analysis/qc_basic_stats/reference)
    #[arg(long, value_name = "DIR")]
    out: Option<PathBuf>,
}

#[derive(Args)]
pub struct ResolveArgs {
    /// The data root (default: $PLANT_ORGANELLE_DATA_ROOT, else the current directory)
    #[arg(long, value_name = "DIR")]
    root: Option<PathBuf>,
    /// The targets (default: ROOT/analysis/linearize/work/resolve_targets.tsv)
    #[arg(long, value_name = "FILE")]
    targets: Option<PathBuf>,
    /// Species and their HiFi read files, tab-separated (default: ROOT/meta/file.txt)
    #[arg(long, value_name = "FILE")]
    meta: Option<PathBuf>,
    /// Threads per job
    #[arg(short, long, default_value_t = 16)]
    threads: u32,
    /// Memory per job, MB
    #[arg(long, default_value_t = 32000)]
    mem_mb: u32,
    /// LSF queue
    #[arg(long, default_value = "normal")]
    queue: String,
    /// Submit only the first N targets (for piloting)
    #[arg(long, default_value_t = 0)]
    limit: usize,
}

#[derive(Args)]
pub struct ResolveOneArgs {
    /// The species (its directory name under data/)
    species: String,
    /// The organelle
    #[arg(value_parser = ["mito", "pltd"])]
    organelle: String,
    /// Its assembly graph
    gfa: PathBuf,
    /// The data root (default: $PLANT_ORGANELLE_DATA_ROOT, else the current directory)
    #[arg(long, value_name = "DIR")]
    root: Option<PathBuf>,
    /// Species and their HiFi read files, tab-separated (default: ROOT/meta/file.txt)
    #[arg(long, value_name = "FILE")]
    meta: Option<PathBuf>,
    /// Intermediates and logs (default: ROOT/analysis/linearize/work)
    #[arg(long, value_name = "DIR")]
    work_dir: Option<PathBuf>,
    /// Where ORGANELLE/SPECIES.resolve.fasta goes (default: ROOT/analysis/linearize/results/resolve)
    #[arg(long, value_name = "DIR")]
    results_dir: Option<PathBuf>,
    /// Threads for minimap2 and GraphAligner
    #[arg(short, long, default_value_t = 16)]
    threads: u32,
}

/// --root, else $PLANT_ORGANELLE_DATA_ROOT, else the current directory.
fn root_of(root: Option<&PathBuf>) -> Result<PathBuf> {
    Ok(match root {
        Some(r) => r.clone(),
        None => match std::env::var_os("PLANT_ORGANELLE_DATA_ROOT").filter(|v| !v.is_empty()) {
            Some(r) => PathBuf::from(r),
            None => std::env::current_dir()?,
        },
    })
}

fn scope(c: &Common, species_list: Option<&PathBuf>, force: bool) -> Result<Scope> {
    rayon::ThreadPoolBuilder::new().num_threads(c.threads as usize).build_global().ok();
    let root = root_of(c.root.as_ref())?;
    let organelles = match c.organelle.as_str() {
        "mito" => vec!["mito"],
        "pltd" => vec!["pltd"],
        _ => vec!["mito", "pltd"],
    };
    let species = species_list.map(|p| species::load_species_list(p)).transpose()?;
    Ok(Scope { root, organelles, species, force })
}

/// Runs a `poa dataset` step.
pub fn run(cmd: Cmd) -> Result<()> {
    match cmd {
        Cmd::Qc(a) => {
            let s = scope(&a.common, a.species_list.as_ref(), a.force)?;
            qc::gfa_stats(&s)?;
            qc::contig_stats(&s)?;
            qc::gene_matrix(&s)?;
            qc::core_genes(&s)?;
            qc::qc_summary(&s)
        }
        Cmd::GfaStats(a) => qc::gfa_stats(&scope(&a.common, a.species_list.as_ref(), a.force)?),
        Cmd::ContigStats(a) => qc::contig_stats(&scope(&a.common, a.species_list.as_ref(), a.force)?),
        Cmd::GeneMatrix(a) => qc::gene_matrix(&scope(&a.common, a.species_list.as_ref(), a.force)?),
        Cmd::CoreGenes(c) => qc::core_genes(&scope(&c, None, false)?),
        Cmd::QcSummary(c) => qc::qc_summary(&scope(&c, None, false)?),
        Cmd::QcReference(a) => {
            let s = scope(&a.common, None, false)?;
            let out = a.out.unwrap_or_else(|| s.root.join("analysis/qc_basic_stats/reference"));
            qc::qc_reference(&s, &out)
        }
        Cmd::Linear(a) => {
            linear::linear(&scope(&a.inc.common, a.inc.species_list.as_ref(), a.inc.force)?, a.node_threshold)
        }
        Cmd::ResolveTargets(a) => {
            linear::resolve_targets(&scope(&a.common, a.species_list.as_ref(), false)?, &a.qc_reason, a.out.as_deref())
        }
        Cmd::ResolveSummary(a) => {
            linear::resolve_summary(&scope(&a.common, None, false)?, a.targets.as_deref(), a.out.as_deref())
        }
        Cmd::Resolve(a) => {
            let root = root_of(a.root.as_ref())?;
            let submit = resolve::Submit {
                targets: a.targets.unwrap_or_else(|| root.join("analysis/linearize/work/resolve_targets.tsv")),
                meta: a.meta.unwrap_or_else(|| root.join("meta/file.txt")),
                threads: a.threads,
                mem_mb: a.mem_mb,
                queue: a.queue,
                limit: a.limit,
            };
            resolve::submit(&root, &submit)
        }
        Cmd::ResolveOne(a) => {
            let root = root_of(a.root.as_ref())?;
            let paths = resolve::Paths {
                meta: a.meta.unwrap_or_else(|| root.join("meta/file.txt")),
                work_dir: a.work_dir.unwrap_or_else(|| root.join("analysis/linearize/work")),
                results_dir: a.results_dir.unwrap_or_else(|| root.join("analysis/linearize/results/resolve")),
            };
            resolve::resolve_one(&a.species, &a.organelle, &a.gfa, &paths, a.threads)
        }
        Cmd::Promote(a) => {
            let s = scope(&a.common, None, false)?;
            promote::promote(&s.root, &s.organelles, a.resolve_dir.as_deref(), a.dry_run)
        }
        Cmd::Reannotate(a) => {
            let s = scope(&a.common, None, false)?;
            promote::reannotate(&s.root, &a.promotion_log, a.work_dir.as_deref(), a.dry_run)
        }
        Cmd::Restore(a) => {
            let s = scope(&a.common, a.species_list.as_ref(), false)?;
            promote::restore(&s.root, &s.organelles, s.species.as_ref(), a.apply)
        }
    }
}
