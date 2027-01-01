#!/usr/bin/env bash
# py_golden.sh TAG : the Python poa's dataset-scale stages that only read the dataset (qc_basic_stats 01-05,
# qc_reference, linearize 01, 02 and 04), run over the whole plant_organellar_database, as the reference for
# `poa dataset`. ROOT is a node-local scratch dir whose data/ and meta/ are symlinks to the dataset's (nothing
# copied, nothing in the dataset written); analysis/ starts empty, but for linearize/results/resolve/ (a symlink to
# the dataset's, read by 04). Then a --species-list run of 01-03 with --force (io_utils.merge_rows' path) on top.
# Keeps build/rustport/dataset_golden/TAG.tar.gz: analysis/ (but the resolve symlink), qcref/, and each step's
# stderr and wall time in steps/. Run as one job: bq -m 8G -n 1 -t 12h -J rpd_py -- dev/rustport/dataset/py_golden.sh TAG
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
# the Python poa, frozen (git archive of the commit in its COMMIT file): the working tree no longer has it
PYSRC=${PYSRC:-$P/src_dataset/src}
D=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organellar_database
TAG=${1:?tag}
OUT=$P/dataset_golden; mkdir -p "$OUT"
W=$(mktemp -d /tmp/rpd_py.XXXXXX); trap 'rm -rf "$W"' EXIT
ROOT=$W/root
mkdir -p "$ROOT/analysis/linearize/results" "$W/steps" "$W/qcref"
ln -s "$D/data" "$ROOT/data"; ln -s "$D/meta" "$ROOT/meta"
ln -s "$D/analysis/linearize/results/resolve" "$ROOT/analysis/linearize/results/resolve"
PIPE=$PYSRC/poa/pipeline
PY=(env -i HOME="$HOME" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/tmp PLANT_ORGANELLE_DATA_ROOT="$ROOT"
    PYTHONPATH=$PYSRC PATH=$P/tools:$R/build/pkgenv/bin:/usr/bin:/bin $R/build/pkgenv/bin/python)
# one step: NAME, then the python arguments; stderr and wall seconds kept
step() {
  local name=$1; shift
  local t0=$SECONDS
  (cd "$ROOT" && "${PY[@]}" "$@") 2> "$W/steps/$name.err" || { echo "step $name failed"; tail "$W/steps/$name.err"; exit 1; }
  echo -e "$name\t$((SECONDS - t0))" >> "$W/steps/times.tsv"
  echo "[$(date +%T)] $name done in $((SECONDS - t0)) s"
}
grep -o -m1 -w 'avx512f' /proc/cpuinfo > "$W/steps/cpu.txt" || echo none > "$W/steps/cpu.txt"
step 01_gfa_stats $PIPE/qc_basic_stats/src/01_gfa_stats.py
step 02_contig_stats $PIPE/qc_basic_stats/src/02_contig_stats.py
step 03_gene_matrix $PIPE/qc_basic_stats/src/03_gene_matrix.py
step 04_core_gene_list $PIPE/qc_basic_stats/src/04_core_gene_list.py
step 05_qc_summary $PIPE/qc_basic_stats/src/05_qc_summary.py
# 04 sorts with pandas' unstable quicksort: the order of genes with equal pct_present is numpy argsort's, which may
# use x86-simd-sort on this CPU. The same tables with numpy's SIMD dispatch off (numpy >= 2.4's feature groups; the
# older names, AVX2 and so on, are accepted but leave X86_V3 on): the order poa reproduces (compare_dataset.py).
(cd "$ROOT" && env -i HOME="$HOME" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$PYSRC \
  NPY_DISABLE_CPU_FEATURES="X86_V3 X86_V4 AVX512_ICL AVX512_SPR" \
  $R/build/pkgenv/bin/python -c '
import importlib.util, sys
import numpy as np, pandas as pd
spec = importlib.util.spec_from_file_location("m04", sys.argv[1]); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
res = sys.argv[2]
gs = pd.read_csv(f"{res}/gfa_stats.tsv", sep="\t", dtype=str)
for org in ("mito", "pltd"):
    gm = pd.read_csv(f"{res}/gene_matrix_{org}.tsv", sep="\t")
    m.compute_core_genes(gm, m.eligible_species(gs, org)).to_csv(f"{sys.argv[3]}/core_genes_nosimd_{org}.tsv", sep="\t", index=False)
print(np.show_runtime() or "", file=sys.stderr)
' $PIPE/qc_basic_stats/src/04_core_gene_list.py "$ROOT/analysis/qc_basic_stats/results" "$W/steps") 2> "$W/steps/nosimd.err" || echo "nosimd check failed: $(tail -3 "$W/steps/nosimd.err")"
# qc_reference's own main writes into the package; write beside the results instead
step qc_reference -c "import sys; from pathlib import Path; from poa.pipeline.qc_basic_stats.qc_reference import build_qc_reference; build_qc_reference(Path(sys.argv[1]), Path(sys.argv[2]))" "$ROOT/analysis/qc_basic_stats/results" "$W/qcref"
step l01_gfatk_linear $PIPE/linearize/src/01_gfatk_linear.py --organelle both
step l02_select_resolve_targets $PIPE/linearize/src/02_select_resolve_targets.py
step l04_summarize_resolve $PIPE/linearize/src/04_summarize_resolve.py
# the merge path: a few species recomputed into the existing tables (the first 3 and two from the middle, each organelle)
for org in mito plastid; do ls "$D/data/$org" | sed -n '1,3p;700p;1200p'; done | sort -u > "$W/steps/species_list.txt"
cp -r "$ROOT/analysis/qc_basic_stats/results" "$W/steps/results_before_merge"
step m01_gfa_stats $PIPE/qc_basic_stats/src/01_gfa_stats.py --species-list "$W/steps/species_list.txt" --force
step m02_contig_stats $PIPE/qc_basic_stats/src/02_contig_stats.py --species-list "$W/steps/species_list.txt" --force
step m03_gene_matrix $PIPE/qc_basic_stats/src/03_gene_matrix.py --species-list "$W/steps/species_list.txt" --force
step ml01_gfatk_linear $PIPE/linearize/src/01_gfatk_linear.py --species-list "$W/steps/species_list.txt" --force
rm "$ROOT/analysis/linearize/results/resolve"
tar czf "$OUT/$TAG.tar.gz.tmp" -C "$W" root/analysis qcref steps && mv "$OUT/$TAG.tar.gz.tmp" "$OUT/$TAG.tar.gz"
echo "kept $OUT/$TAG.tar.gz ($(du -h "$OUT/$TAG.tar.gz" | cut -f1))"
