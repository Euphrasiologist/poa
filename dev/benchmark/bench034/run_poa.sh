#!/usr/bin/env bash
# run_poa.sh TAG : line $LSB_JOBINDEX of genomes.tsv (name, mito FASTA, set) through poa 0.3.4 `poa run`, as shipped:
# mito only, lineage auto, one thread (PMGA ran on one core), with the release builds of orfedit 0.2.2, transsplice
# 0.3.4 and gfatk 0.7.0 (build/rnaedit/rel034/bin). Tables to build/rnaedit/pilot/TAG/NAME (where the scorers look);
# /usr/bin/time -v to build/bench034/time/TAG.NAME.txt
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; B=$R/build/bench034; TAG=$1
IFS=$'\t' read -r S F SET < <(sed -n "${LSB_JOBINDEX}p" $B/genomes.tsv)
O=$R/build/rnaedit/pilot/$TAG/$S; rm -rf $O; mkdir -p $(dirname $O) $B/time
E="env -i HOME=$HOME PYTHONNOUSERSITE=1 TMPDIR=/tmp PYTHONPATH=$R/src PATH=$R/build/rnaedit/rel034/bin:$R/build/pkgenv/bin:/usr/bin:/bin"
/usr/bin/time -v -o $B/time/$TAG.$S.txt $E poa run --mito $F -o $O -n $S --lineage auto -t 1 > $O.log 2>&1; rc=$?
rm -rf $O/work
exit $rc
