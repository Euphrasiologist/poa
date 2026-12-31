"""hybrid.py run ARGS : `poa run ARGS` on the frozen Python poa, with the stages named in $POA_RS_STAGES
(comma-separated: nhmmscan, trnascan, rrna, combined_gff, gene_calls, editing,
trans_splicing, unitig_map, linearization_qc, low_depth_paths, gff_export) run by the Rust port instead ($POA_RS, its
binary: `poa stage NAME`). The rest of the run is the Python poa's, so the golden harness can check one ported
stage at a time against the Python poa's own outputs (run_case.sh with POA_ENTRY=this file).

It replaces poa.run's stage functions, which run() looks up as it goes; poa's source is left as it is."""

import os
import subprocess
import sys

import poa.run as R
from poa.cli import main
from poa.pipeline.common.errors import StageError

RS = os.environ["POA_RS"]
STAGES = {s for s in os.environ.get("POA_RS_STAGES", "").split(",") if s}


def call(stage, root, organelles, *opts):
    cmd = [RS, "stage", stage, "--work", str(root), "--organelles", ",".join(organelles), *map(str, opts)]
    sys.stdout.flush()
    sys.stderr.flush()
    if subprocess.run(cmd).returncode != 0:
        raise StageError(f"the Rust {stage} failed: {' '.join(cmd)}")


def flags(force=False, qc_status=None, species=None):
    if species is not None:
        raise StageError("the Rust stages take no species list")
    return [*(["--qc-status", ",".join(qc_status)] if qc_status is not None else []), *(["--force"] if force else [])]


def nhmmscan(root, organelles, *, cpu=2, jobs=1, qc_status=("pass",), force=False, evalue="1e-5", species=None):
    call("nhmmscan", root, organelles, "--threads", cpu, "--evalue", evalue, *flags(force, qc_status, species))


def trnascan(root, organelles, *, threads=2, jobs=1, qc_status=("pass",), force=False, full=False, species=None):
    call("trnascan", root, organelles, "--threads", threads, *flags(force, qc_status, species), *(["--full"] if full else []))


def rrna(root, organelles, *, threads=1, jobs=1, qc_status=("pass",), force=False, evalue="1e-5", species=None):
    call("rrna", root, organelles, "--threads", threads, "--evalue", evalue, *flags(force, qc_status, species))


def combined_gff(root, organelles, *, force=False, species=None):
    call("combined-gff", root, organelles, *flags(force, None, species))


def gene_calls(root, organelles, *, species=None):
    call("gene-calls", root, organelles, *flags(False, None, species))


def editing(root, organelles=("mito", "pltd"), *, gene_calls=None, threads=4, lineage="auto", species=None, **other):
    if other:
        raise StageError(f"the Rust editing stage takes no {sorted(other)}")
    call("editing", root, organelles, "--threads", threads, "--lineage", lineage,
         *(["--gene-calls", gene_calls] if gene_calls else []), *flags(False, None, species))


def trans_splicing(root, *, gene_calls=None, threads=4, lineage="auto", organelles=("mito", "pltd"), species=None, **other):
    if other:
        raise StageError(f"the Rust trans_splicing stage takes no {sorted(other)}")
    call("trans-splicing", root, organelles, "--threads", threads, "--lineage", lineage,
         *(["--gene-calls", gene_calls] if gene_calls else []), *flags(False, None, species))


def unitig_map(root, organelles=("mito", "pltd"), *, species=None, qc_status=("pass",), jobs=1, force=False):
    call("unitig-map", root, organelles, *flags(force, qc_status, species))


def linearization_qc(root, organelles=("mito", "pltd"), *, species=None):
    call("linearization-qc", root, organelles, *flags(False, None, species))
    return root / "analysis" / "unitig_coords" / "results" / "linearization_qc.tsv"


def low_depth_paths(root, *, species=None, gene_calls=None):
    call("low-depth-paths", root, ("mito",), *(["--gene-calls", gene_calls] if gene_calls else []), *flags(False, None, species))
    return root / "analysis" / "qc_basic_stats" / "results" / "low_depth_paths.tsv"


def gff_export(root, organelles=("mito", "pltd"), *, species=None, gene_calls=None):
    call("gff-export", root, organelles, *(["--gene-calls", gene_calls] if gene_calls else []), *flags(False, None, species))
    return root / "analysis" / "gff_export" / "results"


def transfers(root, organelles=("mito", "pltd"), *, cross_search=True, cross_align=True, species=None, cpu=2, jobs=1, qc_status=("pass",), force=False):
    call("transfers", root, organelles, "--cpu", cpu, *(["--cross-search"] if cross_search else []),
         *(["--cross-align"] if cross_align else []), *flags(force, qc_status, species))
    return root / "analysis" / "denovo_annotation" / "results" / "organelle_transfers.tsv"


def sample_qc(root, organelles=("mito", "pltd"), *, gene_calls=None, genus=None):
    call("sample-qc", root, organelles, *(["--gene-calls", gene_calls] if gene_calls else []), *(["--genus", genus] if genus else []))
    return root / "analysis" / "qc_basic_stats" / "results" / "sample_qc.tsv"


PORTED = {
    "nhmmscan": ("run_nhmmscan", nhmmscan),
    "trnascan": ("run_trnascan", trnascan),
    "rrna": ("run_rrna", rrna),
    "combined_gff": ("build_combined_gff", combined_gff),
    "gene_calls": ("build_gene_calls", gene_calls),
    "editing": ("scan_editing", editing),
    "trans_splicing": ("reconstruct", trans_splicing),
    "unitig_map": ("build_unitig_maps", unitig_map),
    "linearization_qc": ("linearization_qc", linearization_qc),
    "low_depth_paths": ("low_depth_paths", low_depth_paths),
    "transfers": ("find_transfers", transfers),
    "gff_export": ("build_gff", gff_export),
    "qc": ("sample_qc", sample_qc),
}
if unknown := STAGES - set(PORTED):
    sys.exit(f"[err] no Rust stage {sorted(unknown)}; there are {sorted(PORTED)}")
for s in sorted(STAGES):
    setattr(R, PORTED[s][0], PORTED[s][1])
print(f"[hybrid] Rust stages: {', '.join(sorted(STAGES)) or 'none'} ({RS})", file=sys.stderr)
sys.argv[0] = "poa"
main()
