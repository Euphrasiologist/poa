#!/usr/bin/env bash
# run_pga.sh MODE : line $LSB_JOBINDEX of test_set.tsv (after its header) through PGA (github quxiaojian/PGA 0683a0e; PGA.nodollar.pl: no $ in its temp-file names, which the shell expanded),
# default options, on node-local /tmp, BLAST+ 2.16.0. MODE amb: PGA's bundled Amborella trichopoda reference (as its paper
# annotated angiosperms); close: the same-family (else same-order) RefSeq plastome of refs.tsv, Amborella where there is
# none. GenBank to results/pga_MODE/ACC.gb, warning log beside it, /usr/bin/time -v to time/pga_MODE.ACC.txt
set -uo pipefail
B=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator/build/pltd_bench; M=$1
A=$(sed -n "$((LSB_JOBINDEX + 1))p" $B/test_set.tsv | cut -f1); O=$B/results/pga_$M
W=/tmp/pga_${M}_${LSB_JOBID}_$LSB_JOBINDEX; rm -rf $W; mkdir -p $W/ref $W/target $O $B/time
ref=$(awk -F'\t' -v a=$A '$1==a{print $2}' $B/refs.tsv)
if [ $M = close ] && [ -n "$ref" ]; then cp $B/refgb/$ref.gb $W/ref/; else cp $B/PGA/plastomes/Amborella_trichopoda.gb $W/ref/; fi
cp $B/fa/$A.fasta $W/target/$A.fasta
cd $W; export PATH=/software/team301/ncbi-blast-2.16.0+/bin:$PATH
/usr/bin/time -v -o $B/time/pga_$M.$A.txt perl $B/PGA/PGA.nodollar.pl -r ref -t target -o out > $O/$A.stdout 2>&1; rc=$?
cp out/*.gb $O/$A.gb 2>/dev/null; cp out/warning.log $O/$A.warning.log 2>/dev/null
cd /; rm -rf $W; exit $rc
