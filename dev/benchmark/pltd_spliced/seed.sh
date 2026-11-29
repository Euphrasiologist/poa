#!/bin/bash
# seed.sh TAG : array element $LSB_JOBINDEX of build/rnaedit/pilot/ang_rna_final.list (the 111 DToL angiosperms with RNA)
# through poa from the working tree (petB/petD/rpl16 spliced, interim RefSeq templates bounded by introns.tsv) with
# transsplice 0.3.5 (build/pltd_bench/tools035), both organelles' contig FASTAs as the 24 Nov seeds (run2_seed.sh), into
# build/rnaedit/pilot/TAG/SPECIES - the gene models rna_refs.py reads RNA-edited loci from
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; D=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organellar_database/data
S=$(sed -n "${LSB_JOBINDEX}p" $R/build/rnaedit/pilot/ang_rna_final.list); TAG=$1
O=$R/build/rnaedit/pilot/$TAG/$S; rm -rf $O; mkdir -p $(dirname $O)
env -i HOME=$HOME PYTHONNOUSERSITE=1 TMPDIR=/tmp PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$R/src PATH=$R/build/pltd_bench/tools035:$R/build/pkgenv/bin:/usr/bin:/bin \
  python -m poa.cli run --mito $(ls $D/mito/$S/*.mito.ctg.fasta | head -1) --pltd $(ls $D/plastid/$S/*.pltd.ctg.fasta | head -1) -o $O -n $S --lineage auto -t 1 > $O.log 2>&1; rc=$?
rm -rf $O/work
exit $rc
