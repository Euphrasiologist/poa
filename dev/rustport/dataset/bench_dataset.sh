#!/usr/bin/env bash
# bench_dataset.sh TAG POA : wall time and peak memory of the dataset steps that only read the dataset (qc_basic_stats
# 01-05, linearize 01), the Python scripts against `poa dataset` on one and four threads, in one job on one node, over
# the whole plant_organellar_database. Each run starts from an empty analysis/ in node-local scratch (data/ and meta/
# symlinked, as in py_golden.sh). First every input the steps read is read once, so the page cache is warm for all.
# Order: Python, poa -t 1, poa -t 4. Writes build/rustport/dataset_golden/TAG.bench.tsv (step, run, seconds, max RSS KB,
# status: a failed step is recorded, not fatal; the Python's linear stops when one graph passes its 120 s limit).
# Run as: bq -m 8G -n 4 -t 4h -J rpd_bench -- dev/rustport/dataset/bench_dataset.sh TAG POA
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
# the Python poa, frozen (git archive of the commit in its COMMIT file): the working tree no longer has it
PYSRC=${PYSRC:-$P/src_dataset/src}
D=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organellar_database
TAG=${1:?tag}; POA=${2:?frozen poa binary}
OUT=$P/dataset_golden/$TAG.bench.tsv
W=$(mktemp -d /tmp/rpd_bench.XXXXXX); trap 'rm -rf "$W"' EXIT
echo "[$(date +%T)] warming the page cache on $(hostname)"
find "$D/data/mito" "$D/data/plastid" -maxdepth 2 -type f \( -name '*.gfa' -o -name '*.ctg.fasta' -o -name '*.ctg.bed' \) \
  -print0 | xargs -0 cat > /dev/null
PIPE=$PYSRC/poa/pipeline
fresh() {
  rm -rf "$W/root"; mkdir -p "$W/root/analysis/linearize/results"
  ln -s "$D/data" "$W/root/data"; ln -s "$D/meta" "$W/root/meta"
}
# time_step RUN STEP CMD...: one row of the table
time_step() {
  local run=$1 step=$2; shift 2
  (cd "$W/root" && /usr/bin/time -f '%e %M' -o "$W/t" env -i HOME="$HOME" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 \
    TMPDIR=/tmp PLANT_ORGANELLE_DATA_ROOT="$W/root" PYTHONPATH=$PYSRC PATH=$P/tools:$R/build/pkgenv/bin:/usr/bin:/bin \
    "$@") > /dev/null 2> "$W/err" || { echo "$run $step failed: $(grep -v '^\s' "$W/err" | tail -1)"; status=failed; }
  read -r secs kb < <(grep -E '^[0-9.]+ [0-9]+$' "$W/t" | tail -1)
  printf '%s\t%s\t%s\t%s\t%s\n' "$step" "$run" "$secs" "$kb" "${status:-ok}" | tee -a "$OUT.tmp"
  unset status
}
printf 'step\trun\tseconds\tmax_rss_kb\tstatus\n' > "$OUT.tmp"
echo "host $(hostname)" > "$OUT.host"
PY=$R/build/pkgenv/bin/python
fresh
for s in 01_gfa_stats 02_contig_stats 03_gene_matrix 04_core_gene_list 05_qc_summary; do
  time_step python "$s" "$PY" "$PIPE/qc_basic_stats/src/$s.py"
done
time_step python l01_gfatk_linear "$PY" "$PIPE/linearize/src/01_gfatk_linear.py" --organelle both
for t in 1 4; do
  fresh
  for s in 01_gfa_stats:gfa-stats 02_contig_stats:contig-stats 03_gene_matrix:gene-matrix 04_core_gene_list:core-genes \
           05_qc_summary:qc-summary l01_gfatk_linear:linear; do
    time_step "poa_t$t" "${s%%:*}" "$POA" dataset "${s#*:}" -t "$t"
  done
done
mv "$OUT.tmp" "$OUT"
echo "kept $OUT"
