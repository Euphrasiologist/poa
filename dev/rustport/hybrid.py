"""hybrid.py run ARGS : `poa run ARGS` on the frozen Python poa, with the stages named in $POA_RS_STAGES
(comma-separated: nhmmscan, trnascan, rrna, combined_gff, gene_calls, editing,
trans_splicing, gff_export) run by the Rust port instead ($POA_RS, its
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


def gff_export(root, organelles=("mito", "pltd"), *, species=None, gene_calls=None):
    call("gff-export", root, organelles, *(["--gene-calls", gene_calls] if gene_calls else []), *flags(False, None, species))
    return root / "analysis" / "gff_export" / "results"


PORTED = {
    "nhmmscan": ("run_nhmmscan", nhmmscan),
    "trnascan": ("run_trnascan", trnascan),
    "rrna": ("run_rrna", rrna),
    "combined_gff": ("build_combined_gff", combined_gff),
    "gene_calls": ("build_gene_calls", gene_calls),
    "editing": ("scan_editing", editing),
    "trans_splicing": ("reconstruct", trans_splicing),
    "gff_export": ("build_gff", gff_export),
}
if unknown := STAGES - set(PORTED):
    sys.exit(f"[err] no Rust stage {sorted(unknown)}; there are {sorted(PORTED)}")
for s in sorted(STAGES):
    setattr(R, PORTED[s][0], PORTED[s][1])
print(f"[hybrid] Rust stages: {', '.join(sorted(STAGES)) or 'none'} ({RS})", file=sys.stderr)
sys.argv[0] = "poa"
main()
