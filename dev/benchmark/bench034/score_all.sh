#!/bin/bash
# score_all.sh : score the 0.3.4 held-out runs once they are in (and the 24 Nov J runs again with today's scorers):
# PMGA's ten genomes and five edited ones, the 19 RefSeq genomes, the 111 dataset angiosperms against their RNA
# (mito, plastid, every call against the reads), the five of the PMGA comparison, and the held-out table
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; H=$R/build/rnaedit; B=$R/build/bench034
$B/score_pmga.sh gR34 poa:ang_gR34
$B/score_pmga.sh nov26 poa:ang_gJ
cd $H && rm -rf pilot/ang_rR34/_work.* pilot/ang_gR34/_work.*
env LIST=ang_rna_final.list bash pilot/site_score3.sh ds ang_rR34
cd $H/pilot && ln -sfn ang_rR34 ang_rR34_p5 && cd $H && bash pilot/p5_assess3.sh ang_rR34_p5
cd $H && env -i HOME=$HOME PYTHONNOUSERSITE=1 PATH=$R/build/pkgenv/bin:/usr/bin:/bin python $B/heldout_table2.py "24 November=ang_rJ" "0.3.4=ang_rR34" > $B/heldout_angio.tsv
cat $B/heldout_angio.tsv
