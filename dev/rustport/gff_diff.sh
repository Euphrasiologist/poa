#!/usr/bin/env bash
# gff_diff.sh BIN DIR... : for each fixture DIR (keep_work.sh's DIR/CASE), runs BIN's gff-export stage on its work/,
# with the Python's results moved aside, and diffs the two result trees (DIR/gff.diff); the Python's go back after.
set -uo pipefail
bin=$1; shift
for d in "$@"; do
  w=$d/out/work; r=$w/analysis/gff_export/results
  orgs=$(ls $w/data | sed 's/plastid/pltd/' | paste -sd,)
  mv $r $r.py
  $bin stage gff-export --work $w --organelles $orgs --gene-calls $w/analysis/denovo_annotation/results/gene_calls.tsv 2> $d/gff_rs.err
  rc=$?
  if diff -r $r.py $r > $d/gff.diff; then echo "$(basename $d): exit $rc, identical"
  else echo "$(basename $d): exit $rc, $(grep -c '^[<>]' $d/gff.diff) lines differ"; fi
  rm -rf $r; mv $r.py $r
done
