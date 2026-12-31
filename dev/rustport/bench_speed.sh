#!/usr/bin/env bash
# bench_speed.sh POA_RS THREADS CASE_INDEX... : the Python poa (src_golden, as run_case.sh runs it) and the Rust binary
# POA_RS timed on the same node, one after the other on each case of build/rustport/cases.tsv (Python first on odd
# positions, Rust first on even ones), each `poa run ... -t THREADS` in node-local scratch. Prints TSV to stdout:
# case, tool, threads, wall seconds, peak RSS MB, exit status. Run it as one job with -n THREADS.
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
RS=${1:?Rust binary}; T=${2:?threads}; shift 2
echo -e "case\ttool\tthreads\twall_s\tpeak_rss_mb\texit"
pos=0
for i in "$@"; do
  pos=$((pos + 1))
  IFS=$'\x1f' read -r CASE KIND MITO MGFA PLTD PGFA EXTRA < <(sed -n "$((i + 1))p" $P/cases.tsv | tr '\t' '\037')
  args=()
  [ -n "$MITO" ] && args+=(--mito "$MITO"); [ -n "$MGFA" ] && args+=(--mito-gfa "$MGFA")
  [ -n "$PLTD" ] && args+=(--pltd "$PLTD"); [ -n "$PGFA" ] && args+=(--pltd-gfa "$PGFA")
  name=$(echo "$CASE" | sed 's/^[a-z]*_//; s/[^A-Za-z0-9_-]/_/g')
  order=(python rust); [ $((pos % 2)) -eq 0 ] && order=(rust python)
  for tool in "${order[@]}"; do
    W=$(mktemp -d /tmp/rpbench.XXXXXX)
    cmd=(python -m poa.cli); [ $tool = rust ] && cmd=("$RS")
    (cd $W && /usr/bin/time -f '%e %M' -o $W/time env -i HOME=$HOME PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$W \
      PYTHONPATH=$P/src_golden/src PATH=$P/tools:$R/build/pkgenv/bin:/software/team301/ncbi-blast-2.16.0+/bin:/usr/bin:/bin \
      "${cmd[@]}" run "${args[@]}" -n "$name" -o $W/out --lineage auto -t $T $EXTRA > $W/stdout 2> $W/stderr)
    rc=$?
    read -r wall rss < $W/time
    echo -e "$CASE\t$tool\t$T\t$wall\t$((rss / 1024))\t$rc"
    rm -rf "$W"
  done
done
