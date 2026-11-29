#!/usr/bin/env bash
# run_transfer.sh NAME MITO PLTD : poa 0.3.4 with --cross-search --cross-align on a RefSeq mitogenome and the same species'
# RefSeq plastome (release tools; BLAST 2.16.0), into bench034/transfer/NAME; for PMGA's plastid-derived genes (dataset 2)
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; B=$R/build/bench034
O=$B/transfer/$1; rm -rf $O; mkdir -p $B/transfer
env -i HOME=$HOME PYTHONNOUSERSITE=1 TMPDIR=/tmp PYTHONPATH=$R/src PATH=$R/build/rnaedit/rel034/bin:$R/build/pkgenv/bin:/software/team301/ncbi-blast-2.16.0+/bin:/usr/bin:/bin \
  poa run --mito $2 --pltd $3 -n $1 -o $O -t ${LSB_DJOB_NUMPROC:-1} --cross-search --cross-align > $O.log 2>&1
rm -rf $O/work
