#!/usr/bin/env bash
# run_case.sh TAG : case $LSB_JOBINDEX of build/rustport/cases.tsv through the frozen Python poa (src_golden, tools/),
# one thread, in node-local scratch; writes golden/TAG/CASE.md5 (path, md5, bytes of every output file but logs/, and
# the exit status) and golden/TAG/CASE.tar.gz (the outputs). With POA_ENTRY=dev/rustport/hybrid.py, POA_RS (the Rust
# port's binary) and POA_RS_STAGES, the stages named run on the Rust port instead (see hybrid.py); with POA_BIN (the
# Rust port's binary), its `poa run` runs instead of the Python.
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport; TAG=${1:?tag}
# split on \x1f, not tab: a tab in IFS counts as whitespace, so `read` would merge runs of tabs and drop the empty
# fields (a plastid-only case's empty mito columns), shifting the rest left
IFS=$'\x1f' read -r CASE KIND MITO MGFA PLTD PGFA EXTRA < <(sed -n "$((LSB_JOBINDEX + 1))p" $P/cases.tsv | tr '\t' '\037')
W=$(mktemp -d /tmp/rustport.XXXXXX); trap 'rm -rf "$W"' EXIT
mkdir -p $P/golden/$TAG
args=()
[ -n "$MITO" ] && args+=(--mito "$MITO"); [ -n "$MGFA" ] && args+=(--mito-gfa "$MGFA")
[ -n "$PLTD" ] && args+=(--pltd "$PLTD"); [ -n "$PGFA" ] && args+=(--pltd-gfa "$PGFA")
name=$(echo "$CASE" | sed 's/^[a-z]*_//; s/[^A-Za-z0-9_-]/_/g')
cd $W
entry=(-m poa.cli); [ -n "${POA_ENTRY:-}" ] && entry=("$POA_ENTRY")
# POA_BIN: the Rust port's own `poa run` instead of the Python
cmd=(python "${entry[@]}"); [ -n "${POA_BIN:-}" ] && cmd=("$POA_BIN")
/usr/bin/time -f '%e %M' -o $W/time env -i HOME=$HOME PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$W \
  POA_RS=${POA_RS:-} POA_RS_STAGES=${POA_RS_STAGES:-} \
  PYTHONPATH=$P/src_golden/src PATH=$P/tools:$R/build/pkgenv/bin:/software/team301/ncbi-blast-2.16.0+/bin:/usr/bin:/bin \
  "${cmd[@]}" run "${args[@]}" -n "$name" -o $W/out --lineage auto -t 1 $EXTRA > $W/stdout 2> $W/stderr
rc=$?
rm -rf $W/out/work
{
  echo -e "#exit\t$rc"
  (cd $W/out 2>/dev/null && find . -type f ! -path './logs/*' | sort | while read -r f; do echo -e "${f#./}\t$(md5sum < "$f" | cut -c1-32)\t$(stat -c %s "$f")"; done)
} > $P/golden/$TAG/$CASE.md5
cp $W/stdout $W/stderr $W/time $W/out/ 2>/dev/null
tar czf $P/golden/$TAG/$CASE.tar.gz -C $W out
exit $rc
