#!/bin/bash
# score_pmga.sh LABEL SOURCE : the PMGA comparison's scorers (build/rnaedit/pilot) on one source, poa:TAG or pmga:DIR/FILE:
# gene models of the ten RefSeq mitogenomes, then edits and proteins of the five with RNA-edited annotations.
# For a poa source also the 19-genome set. Tables to build/rnaedit/pilot/LABEL_*.tsv
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; H=$R/build/rnaedit; cd $H
E="env -i HOME=$HOME PYTHONNOUSERSITE=1 TMPDIR=/tmp PYTHONPATH=$R/src PATH=$H/rel034/bin:$R/build/pkgenv/bin:/usr/bin:/bin"
L=$1; S=$2; ES=${3:-$S}
P5="Arabidopsis_thaliana_refseq Oryza_sativa_refseq Beta_vulgaris_refseq Brassica_napus_refseq Silene_latifolia_refseq"
echo "== $L ($S)"
$E python pilot/score_models.py ${L}_p10 $S $(cat pilot/ang_gb.list) 2>&1 | grep -A3 'CDS with every exon'
$E python pilot/edit_score.py ${L}_p5 $ES $P5 2>&1 | grep TOTAL
$E python pilot/prot_score.py ${L}_p5 $S $P5 2>&1 | grep TOTAL
if [ "${S%%:*}" = poa ]; then
  $E python pilot/score_models.py ${L}_p19 $S $(cat pilot/ang_all.list) 2>&1 | grep 'CDS with every exon'
  $E python pilot/edit_score.py ${L}_p19 $S $(cat pilot/ang_edset.list) 2>&1 | grep TOTAL
fi
