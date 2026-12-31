//! poa: the Rust port of `poa run`, in progress. For now it runs single stages of the Python
//! poa's pipeline on a work directory the Python poa set up (`poa stage ...`), so that the
//! port's golden harness (dev/rustport/) can swap them in one by one.

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand};
use poa::{data, denovo, editing, gff, splicing};

#[derive(Parser)]
#[command(name = "poa", version, about = "Plant organelle annotator (Rust port, in progress)")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// One stage of poa run on a work directory (OUTDIR/work) set up by the Python poa
    #[command(subcommand)]
    Stage(Stage),
    /// tRNAscan-SE itself (mmhm-trnascan): the tRNA stage runs each scan in a process of its own
    #[command(name = "tRNAscan-SE", hide = true, disable_help_flag = true, disable_version_flag = true)]
    TrnascanSe {
        #[arg(trailing_var_arg = true, allow_hyphen_values = true, num_args = 0..)]
        args: Vec<std::ffi::OsString>,
    },
    /// Unpack the embedded pipeline references (if not done yet) and print where they are
    #[command(hide = true)]
    PipelineDir,
}

#[derive(Subcommand)]
enum Stage {
    /// nhmmscan of each assembly against its organelle's oatkDB database, filtered, as GFF
    Nhmmscan(ScanArgs),
    /// tRNAscan-SE -O -I (mmhm-trnascan) on each assembly
    Trnascan(TrnaArgs),
    /// rRNA genes: nhmmer with the plant rRNA models, as barrnap 0.9 would report them
    Rrna(ScanArgs),
    /// One GFF per assembly from the three scans'
    CombinedGff(Common),
    /// gene_calls.tsv from the combined GFFs
    GeneCalls(Common),
    /// RNA editing: orfedit on the gene calls, under each species' reference lineage
    Editing(EditArgs),
    /// Spliced genes: transsplice on every call of their exons, on each species' lineage's templates
    TransSplicing(EditArgs),
    /// One GFF3 per assembly from the gene calls and their corrections (and a unitig-level one)
    GffExport(GffArgs),
}

#[derive(Args)]
struct Common {
    /// The data root: data/{mito,plastid}/NAME/ and analysis/ under it
    #[arg(long)]
    work: PathBuf,
    /// Comma-separated: mito, pltd
    #[arg(long, value_delimiter = ',', default_value = "mito,pltd")]
    organelles: Vec<String>,
    /// Recompute outputs that exist already
    #[arg(long)]
    force: bool,
}

#[derive(Args)]
struct ScanArgs {
    #[command(flatten)]
    common: Common,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// The E-value below which hits are kept
    #[arg(long, default_value = "1e-5")]
    evalue: String,
    /// The QC statuses scanned, if analysis/qc_basic_stats/results/qc_summary.tsv exists
    #[arg(long, value_delimiter = ',', default_value = "pass")]
    qc_status: Vec<String>,
}

#[derive(Args)]
struct TrnaArgs {
    #[command(flatten)]
    common: Common,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    #[arg(long, value_delimiter = ',', default_value = "pass")]
    qc_status: Vec<String>,
    /// Without tRNAscan-SE's --mid filter
    #[arg(long)]
    full: bool,
}

#[derive(Args)]
struct EditArgs {
    #[command(flatten)]
    common: Common,
    #[arg(long, default_value_t = 4)]
    threads: usize,
    /// auto (chosen per species), or the lineage to force: angiosperm, moss, liverwort, fern,
    /// horsetail, lycophyte
    #[arg(long, default_value = "auto")]
    lineage: String,
    /// The gene calls to correct (default: analysis/denovo_annotation/results/gene_calls.tsv)
    #[arg(long)]
    gene_calls: Option<PathBuf>,
}

#[derive(Args)]
struct GffArgs {
    #[command(flatten)]
    common: Common,
    /// The raw gene calls (default: analysis/denovo_annotation/results/gene_calls.tsv)
    #[arg(long)]
    gene_calls: Option<PathBuf>,
}

fn pool(threads: usize) {
    rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build_global().ok();
}

fn main() -> ExitCode {
    let r = match Cli::parse().cmd {
        Cmd::TrnascanSe { args } => std::process::exit(denovo::trnascan::trnascan_se(args)),
        Cmd::Stage(Stage::Nhmmscan(a)) => {
            pool(a.threads);
            let c = &a.common;
            denovo::nhmmscan::run(&c.work, &c.organelles, &a.evalue, &a.qc_status, c.force)
        }
        Cmd::Stage(Stage::Rrna(a)) => {
            pool(a.threads);
            let c = &a.common;
            denovo::rrna::run(&c.work, &c.organelles, &a.evalue, &a.qc_status, c.force)
        }
        Cmd::Stage(Stage::Trnascan(a)) => {
            let c = &a.common;
            denovo::trnascan::run(&c.work, &c.organelles, a.threads, &a.qc_status, c.force, a.full)
        }
        Cmd::Stage(Stage::CombinedGff(c)) => denovo::combined::run(&c.work, &c.organelles, c.force),
        Cmd::Stage(Stage::GeneCalls(c)) => denovo::gene_calls::run(&c.work, &c.organelles),
        Cmd::Stage(Stage::Editing(a)) => {
            pool(a.threads);
            let c = &a.common;
            editing::run(&c.work, &c.organelles, a.gene_calls.as_deref(), &a.lineage)
        }
        Cmd::Stage(Stage::TransSplicing(a)) => {
            pool(a.threads);
            let c = &a.common;
            splicing::run(&c.work, &c.organelles, a.gene_calls.as_deref(), &a.lineage)
        }
        Cmd::Stage(Stage::GffExport(a)) => gff::run(&a.common.work, &a.common.organelles, a.gene_calls.as_deref()),
        Cmd::PipelineDir => data::pipeline_dir().map(|d| println!("{}", d.display())),
    };
    match r {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("[err] {e:#}");
            ExitCode::FAILURE
        }
    }
}
