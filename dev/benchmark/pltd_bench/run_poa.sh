#!/usr/bin/env bash
# run_poa.sh TAG [SRC] : line $LSB_JOBINDEX of test_set.tsv through poa (--pltd only, lineage auto, one thread, release
# tools build/rnaedit/rel034/bin), poa's code and references from SRC (default the working tree's src/; the 0.3.4
# baseline: `mkdir src034 && git archive 0.3.4 src | tar -x -C src034`, then SRC=src034/src; removed after use). Output to results/TAG/ACC (work/ removed),
# /usr/bin/time -v to time/TAG.ACC.txt
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; B=$R/build/pltd_bench
T=${1:?output tag}; S=${2:-$R/src}; BIN=${BIN:-$R/build/rnaedit/rel034/bin}  # BIN: the orfedit/transsplice/gfatk to use
A=$(sed -n "$((LSB_JOBINDEX + 1))p" $B/test_set.tsv | cut -f1); O=$B/results/$T/$A; rm -rf $O; mkdir -p $B/results/$T $B/time
/usr/bin/time -v -o $B/time/$T.$A.txt env -i HOME=$HOME PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/tmp PYTHONPATH=$S PATH=$BIN:$R/build/pkgenv/bin:/usr/bin:/bin \
  python -m poa.cli run --pltd $B/fa/$A.fasta -o $O -n ${A//./_} --lineage auto -t 1 > $O.log 2>&1; rc=$?
rm -rf $O/work; exit $rc
