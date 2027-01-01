#!/usr/bin/env bash
# rs_golden.sh TAG POA [THREADS] : `poa dataset` (the Rust port) over the whole plant_organellar_database, laid out as
# py_golden.sh lays out the Python reference so the two tarballs compare file for file: ROOT is node-local scratch
# whose data/ and meta/ are symlinks to the dataset's (nothing in the dataset written), analysis/ starts empty but for
# linearize/results/resolve/ (a symlink, read by resolve-summary). Then the same --species-list --force merge run.
# Keeps build/rustport/dataset_golden/TAG.tar.gz. POA is a frozen binary (build/rustport/tools/poa-rs-*).
# Run as one job: bq -q yesterday -m 8G -n 4 -t 2h -J rpd_rs -- dev/rustport/dataset/rs_golden.sh TAG POA 4
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
D=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organellar_database
TAG=${1:?tag}; POA=${2:?frozen poa binary}; T=${3:-4}
OUT=$P/dataset_golden; mkdir -p "$OUT"
W=$(mktemp -d /tmp/rpd_rs.XXXXXX); trap 'rm -rf "$W"' EXIT
ROOT=$W/root
mkdir -p "$ROOT/analysis/linearize/results" "$W/steps" "$W/qcref"
ln -s "$D/data" "$ROOT/data"; ln -s "$D/meta" "$ROOT/meta"
ln -s "$D/analysis/linearize/results/resolve" "$ROOT/analysis/linearize/results/resolve"
# minimap2 2.31 from the same env the Python reference ran with (qc-summary's cross-organelle check)
RUN=(env -i HOME="$HOME" TMPDIR=/tmp PLANT_ORGANELLE_DATA_ROOT="$ROOT" PATH=$R/build/pkgenv/bin:/usr/bin:/bin "$POA" dataset)
# once a minute: the state of the running poa (process state, kernel wait channel per thread, last files open), so a
# stall shows in the job log (a first run sat 16 min at 0 CPU on one node, while the same step took 86 s elsewhere)
( while sleep 60; do
    for p in $(pgrep -u "$(id -u)" -f "^$POA dataset"); do
      echo "[$(date +%T)] monitor: $(ps -o pid=,stat=,etime=,time=,rss= -p "$p") wchan: $(cat /proc/"$p"/task/*/wchan 2>/dev/null | sort | uniq -c | tr '\n' ' ')"
      ls -l /proc/"$p"/fd 2>/dev/null | awk '{print $NF}' | grep -Ev '^(/dev/|pipe:|socket:|anon_inode:)' | tail -2 | sed 's/^/    open: /'
    done
  done ) &
MON=$!
trap 'kill $MON 2>/dev/null; rm -rf "$W"' EXIT
step() {
  local name=$1; shift
  local t0=$SECONDS
  echo "[$(date +%T)] $name started"
  (cd "$ROOT" && /usr/bin/time -f '%M' -o "$W/rss" "${RUN[@]}" "$@") 2> "$W/steps/$name.err" || { echo "step $name failed"; tail "$W/steps/$name.err"; exit 1; }
  echo -e "$name\t$((SECONDS - t0))\t$(tail -1 "$W/rss")" >> "$W/steps/times.tsv"
  echo "[$(date +%T)] $name done in $((SECONDS - t0)) s"
}
"$POA" --version > "$W/steps/version.txt"
step 01_gfa_stats gfa-stats -t "$T"
step 02_contig_stats contig-stats -t "$T"
step 03_gene_matrix gene-matrix -t "$T"
step 04_core_gene_list core-genes -t "$T"
step 05_qc_summary qc-summary -t "$T"
[[ -n "${SKIP_QCREF:-}" ]] || step qc_reference qc-reference --out "$W/qcref"
step l01_gfatk_linear linear -t "$T"
step l02_select_resolve_targets resolve-targets
step l04_summarize_resolve resolve-summary
for org in mito plastid; do ls "$D/data/$org" | sed -n '1,3p;700p;1200p'; done | sort -u > "$W/steps/species_list.txt"
cp -r "$ROOT/analysis/qc_basic_stats/results" "$W/steps/results_before_merge"
step m01_gfa_stats gfa-stats -t "$T" --species-list "$W/steps/species_list.txt" --force
step m02_contig_stats contig-stats -t "$T" --species-list "$W/steps/species_list.txt" --force
step m03_gene_matrix gene-matrix -t "$T" --species-list "$W/steps/species_list.txt" --force
step ml01_gfatk_linear linear -t "$T" --species-list "$W/steps/species_list.txt" --force
rm "$ROOT/analysis/linearize/results/resolve"
tar czf "$OUT/$TAG.tar.gz.tmp" -C "$W" root/analysis qcref steps && mv "$OUT/$TAG.tar.gz.tmp" "$OUT/$TAG.tar.gz"
echo "kept $OUT/$TAG.tar.gz ($(du -h "$OUT/$TAG.tar.gz" | cut -f1))"
