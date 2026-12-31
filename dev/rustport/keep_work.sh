#!/usr/bin/env bash
# keep_work.sh DIR : case $LSB_JOBINDEX of build/rustport/cases.tsv through the frozen Python poa, as run_case.sh runs
# it, but keeping the whole output, work/ included, in DIR/CASE (on Lustre): fixtures for porting a stage, whose
# inputs are in work/ (`poa-rs stage NAME --work DIR/CASE/out/work` on a copy, then diff with the Python's outputs).
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport; D=${1:?dir}
IFS=$'\x1f' read -r CASE KIND MITO MGFA PLTD PGFA EXTRA < <(sed -n "$((LSB_JOBINDEX + 1))p" $P/cases.tsv | tr '\t' '\037')
W=$(mktemp -d /tmp/rustport.XXXXXX); trap 'rm -rf "$W"' EXIT
args=()
[ -n "$MITO" ] && args+=(--mito "$MITO"); [ -n "$MGFA" ] && args+=(--mito-gfa "$MGFA")
[ -n "$PLTD" ] && args+=(--pltd "$PLTD"); [ -n "$PGFA" ] && args+=(--pltd-gfa "$PGFA")
name=$(echo "$CASE" | sed 's/^[a-z]*_//; s/[^A-Za-z0-9_-]/_/g')
cd $W
env -i HOME=$HOME PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$W \
  PYTHONPATH=$P/src_golden/src PATH=$P/tools:$R/build/pkgenv/bin:/software/team301/ncbi-blast-2.16.0+/bin:/usr/bin:/bin \
  python -m poa.cli run "${args[@]}" -n "$name" -o $W/out --lineage auto -t 1 $EXTRA > $W/out.stdout 2> $W/out.stderr
rc=$?
mkdir -p $D/$CASE && rm -rf $D/$CASE/out && mv $W/out $D/$CASE/ && mv $W/out.stdout $W/out.stderr $D/$CASE/
echo "$CASE exit $rc, $(find $D/$CASE -type f | wc -l) files"
exit $rc
