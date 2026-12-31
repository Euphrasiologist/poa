#!/usr/bin/env bash
# stage_diff.sh BIN "STAGE [ARGS]" "PATH..." DIR... : for each fixture DIR (keep_work.sh's DIR/CASE), runs
# `BIN stage STAGE ARGS` on its work/ (WORK in ARGS stands for that work/), with the Python's outputs (PATHs, relative
# to work/analysis) moved aside, and diffs each against the Python's (DIR/STAGE.diff); the Python's go back after.
set -uo pipefail
bin=$1 stage=$2 paths=$3; shift 3
name=${stage%% *}
for d in "$@"; do
  w=$d/out/work; a=$w/analysis
  orgs=$(ls $w/data | sed 's/plastid/pltd/' | paste -sd,)
  for p in $paths; do [ -e $a/$p ] && mv $a/$p $a/$p.py; done
  $bin stage ${stage//WORK/$w} --work $w --organelles $orgs 2> $d/$name.err
  rc=$?
  : > $d/$name.diff
  for p in $paths; do
    if [ -e $a/$p.py ] || [ -e $a/$p ]; then diff -r $a/$p.py $a/$p >> $d/$name.diff 2>&1; fi
  done
  n=$(grep -c '^[<>]\|^Only in\|No such' $d/$name.diff)
  echo "$(basename $d): exit $rc, $([ $n -eq 0 ] && echo identical || echo "$n lines differ")"
  for p in $paths; do rm -rf $a/$p; [ -e $a/$p.py ] && mv $a/$p.py $a/$p; done
done
