//! poa: the plant organelle annotator. `poa run` annotates one sample as the Python poa's does,
//! byte for byte; `poa check` reports the one external program it can use (minimap2) and unpacks
//! the embedded references. The hidden `poa stage ...` runs single stages of `poa run` on a work
//! directory the Python poa set up, so that the port's golden harness (dev/rustport/) can swap
//! them in one by one.

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand};
use poa::{check, data, dataset, denovo, editing, gff, low_depth, run, sample_qc, splicing, transfers, unitig_coords};

#[derive(Parser)]
#[command(
    name = "poa",
    version,
    about = "Plant organelle annotator: mitochondrial and plastid genes, RNA editing, spliced genes, GFF3"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Annotate one sample's mito and/or plastid assembly
    Run(Box<RunCli>),
    /// Check the external program poa run can use (minimap2) and the embedded references
    Check,
    /// Dataset-scale steps over every species of a data root (QC tables, linearisation)
    #[command(subcommand)]
    Dataset(dataset::Cmd),
    /// One stage of poa run on a work directory (OUTDIR/work) set up by the Python poa
    #[command(subcommand, hide = true)]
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
    /// Where each GFA unitig lies on the contigs, and the unitig FASTA (assemblies with a GFA)
    UnitigMap(QcArgs),
    /// How completely the contigs account for their graph's unitigs
    LinearizationQc(Common),
    /// Low-depth side paths in the mito assembly graphs
    LowDepthPaths(GffArgs),
    /// DNA one organelle has taken from the other (--cross-search, --cross-align)
    Transfers(TransferArgs),
    /// One GFF3 per assembly from the gene calls and their corrections (and a unitig-level one)
    GffExport(GffArgs),
    /// The per-sample QC table: pass, flag or fail per organelle assembly
    SampleQc(SampleQcArgs),
}

/// An input file: one that exists and is not a directory (click's Path(exists=True, dir_okay=False)).
fn input_file(s: &str) -> Result<PathBuf, String> {
    let p = PathBuf::from(s);
    if !p.exists() {
        return Err(format!("File '{s}' does not exist."));
    }
    if p.is_dir() {
        return Err(format!("File '{s}' is a directory."));
    }
    Ok(p)
}

/// The output directory: not an existing file (click's Path(file_okay=False)).
fn out_dir(s: &str) -> Result<PathBuf, String> {
    let p = PathBuf::from(s);
    if p.exists() && !p.is_dir() {
        return Err(format!("Directory '{s}' is a file."));
    }
    Ok(p)
}

/// `poa run`'s options, as the Python poa's.
#[derive(Args)]
struct RunCli {
    /// mitochondrial contigs (.fasta, may be .gz)
    #[arg(long, value_name = "FASTA", value_parser = input_file)]
    mito: Option<PathBuf>,
    /// mitochondrial assembly graph, for unitig-level output
    #[arg(long, value_name = "GFA", value_parser = input_file)]
    mito_gfa: Option<PathBuf>,
    /// plastid contigs (.fasta, may be .gz)
    #[arg(long, value_name = "FASTA", value_parser = input_file)]
    pltd: Option<PathBuf>,
    /// plastid assembly graph, for unitig-level output
    #[arg(long, value_name = "GFA", value_parser = input_file)]
    pltd_gfa: Option<PathBuf>,
    /// output directory
    #[arg(short, long, value_parser = out_dir)]
    outdir: PathBuf,
    /// sample name used in output file names (default: the first input's file name up to its first '.')
    #[arg(short, long)]
    name: Option<String>,
    /// reference lineage for mito editing profiles and spliced-gene templates: auto picks the one the
    /// sample's mito genes fit best. moss and liverwort have references of their own, from RefSeq
    /// genomes. fern (ferns; forced, also quillworts and hornworts) uses the angiosperm references with
    /// fern templates and profiles, and reads in-frame stop codons through as U-to-C RNA edits.
    /// horsetail (Equisetum) has exon templates and editing profiles from Equisetum RNA-seq. lycophyte
    /// (clubmosses, Lycopodiaceae) has them from RNA-edited clubmoss genes and reads stops through
    #[arg(long, default_value = "auto", value_parser = ["auto", "angiosperm", "moss", "liverwort", "fern", "horsetail", "lycophyte"])]
    lineage: String,
    /// genus for the QC genome-size check (default: the first word of --name, e.g. Arabidopsis_thaliana)
    #[arg(long)]
    genus: Option<String>,
    /// also search each organelle's contigs with the other organelle's gene models, and mark the other
    /// organelle's genes found there plastid_derived / mito_derived in the GFF and
    /// tables/organelle_transfers.tsv (off by default; one more nhmmscan per organelle)
    #[arg(long)]
    cross_search: bool,
    /// with --mito and --pltd: align the plastid contigs to the mito contigs (dc-megablast, mmat) and mark
    /// the stretches they share in both GFFs, with where each lies in the other (off by default)
    #[arg(long)]
    cross_align: bool,
    /// run tRNAscan-SE without its --mid filter: minutes per genome rather than seconds, for the few weak
    /// tRNA hits (25 bits or less) the filter misses
    #[arg(long)]
    trnascan_full: bool,
    /// threads
    #[arg(short, long, default_value_t = 4, value_parser = clap::value_parser!(u32).range(1..))]
    threads: u32,
    /// replace an existing OUTDIR/work
    #[arg(long)]
    force: bool,
}

impl RunCli {
    fn args(self) -> run::RunArgs {
        run::RunArgs {
            mito: self.mito,
            mito_gfa: self.mito_gfa,
            pltd: self.pltd,
            pltd_gfa: self.pltd_gfa,
            outdir: self.outdir,
            name: self.name,
            lineage: self.lineage,
            genus: self.genus,
            threads: self.threads as usize,
            force: self.force,
            cross_search: self.cross_search,
            cross_align: self.cross_align,
            trnascan_full: self.trnascan_full,
        }
    }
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
struct QcArgs {
    #[command(flatten)]
    common: Common,
    /// The QC statuses run on, if analysis/qc_basic_stats/results/qc_summary.tsv exists
    #[arg(long, value_delimiter = ',', default_value = "pass")]
    qc_status: Vec<String>,
}

#[derive(Args)]
struct GffArgs {
    #[command(flatten)]
    common: Common,
    /// The raw gene calls (default: analysis/denovo_annotation/results/gene_calls.tsv)
    #[arg(long)]
    gene_calls: Option<PathBuf>,
}

#[derive(Args)]
struct TransferArgs {
    #[command(flatten)]
    common: Common,
    /// Each organelle's contigs searched with the other organelle's oatkDB models
    #[arg(long)]
    cross_search: bool,
    /// The plastid contigs aligned to the mito contigs (both organelles)
    #[arg(long)]
    cross_align: bool,
    /// Threads for each search
    #[arg(long, default_value_t = 2)]
    cpu: usize,
    /// The QC statuses searched, if analysis/qc_basic_stats/results/qc_summary.tsv exists
    #[arg(long, value_delimiter = ',', default_value = "pass")]
    qc_status: Vec<String>,
}

#[derive(Args)]
struct SampleQcArgs {
    #[command(flatten)]
    common: Common,
    /// The gene calls core genes are counted from (default:
    /// analysis/denovo_annotation/results/gene_calls.tsv)
    #[arg(long)]
    gene_calls: Option<PathBuf>,
    /// The genus for the size check (default: the first word of each species name)
    #[arg(long)]
    genus: Option<String>,
}

fn pool(threads: usize) {
    rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build_global().ok();
}

fn main() -> ExitCode {
    // End quietly on a closed pipe (`poa check | head`), as command-line tools do, rather than
    // panic in println!: Rust starts with SIGPIPE ignored. poa never writes into a pipe to a
    // program it runs (it only reads tRNAscan-SE's stderr), so nothing else changes.
    // SAFETY: called first, before any thread starts; SIG_DFL is a valid disposition.
    unsafe {
        libc::signal(libc::SIGPIPE, libc::SIG_DFL);
    }
    let r = match Cli::parse().cmd {
        Cmd::TrnascanSe { args } => std::process::exit(denovo::trnascan::trnascan_se(args)),
        Cmd::Check => return ExitCode::from(check::check()),
        Cmd::Dataset(c) => dataset::run(c),
        Cmd::Run(a) => match run::run(&a.args()) {
            Ok(code) => return ExitCode::from(code),
            Err(e) => Err(e),
        },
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
        Cmd::Stage(Stage::UnitigMap(a)) => {
            unitig_coords::build_unitig_maps(&a.common.work, &a.common.organelles, &a.qc_status, a.common.force)
        }
        Cmd::Stage(Stage::LinearizationQc(c)) => unitig_coords::linearization_qc(&c.work, &c.organelles),
        Cmd::Stage(Stage::LowDepthPaths(a)) => low_depth::low_depth_paths(&a.common.work, a.gene_calls.as_deref()),
        Cmd::Stage(Stage::Transfers(a)) => {
            pool(a.cpu);
            let c = &a.common;
            transfers::find_transfers(&c.work, &c.organelles, a.cross_search, a.cross_align, a.cpu, &a.qc_status, c.force)
                .map(|_| ())
        }
        Cmd::Stage(Stage::GffExport(a)) => gff::run(&a.common.work, &a.common.organelles, a.gene_calls.as_deref()),
        Cmd::Stage(Stage::SampleQc(a)) => {
            sample_qc::sample_qc(&a.common.work, &a.common.organelles, a.gene_calls.as_deref(), a.genus.as_deref())
        }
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
