#!/usr/bin/env bash
# parity_hmm.sh : genome $LSB_JOBINDEX of build/rustport/genomes.tsv, HMMER 3.4 / Infernal 1.1.5 against mmhm with
# poa's own options: nhmmscan of the organelle's oatkDB database and of the other organelle's, nhmmer of the rRNA
# models, tRNAscan-SE -O -I --mid on Infernal and on mmhm's cmsearch/cmscan links, and (where MMDIR has it)
# mmhm-trnascan, mmhm's Rust port of tRNAscan-SE, against tRNAscan-SE on Infernal. Tables compared without their '#'
# lines (program, paths, date). One row per check to PARITY/GENOME.tsv; both tables of a check that differs kept in
# PARITY/diff/.
#   MMDIR   the mmhm build: mmhm, tRNAscan-SE.mmhm.conf, optionally mmhm-trnascan (default build/rustport/tools,
#           the 019cc59 build of step 1; build_mmhm.sh makes others)
#   PARITY  where the results go (default build/rustport/parity)
set -uo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
MMDIR=${MMDIR:-$P/tools}; PD=${PARITY:-$P/parity}
IFS=$'\t' read -r GENOME ORG FASTA < <(sed -n "$((LSB_JOBINDEX + 1))p" $P/genomes.tsv)
W=$(mktemp -d /tmp/rpparity.XXXXXX); trap 'rm -rf "$W"' EXIT
# poa searches its own uncompressed copy; HMMER's nhmmer can't read a gzipped target with more than one query
case $FASTA in *.gz) zcat "$FASTA" > $W/target.fa; FASTA=$W/target.fa ;; esac
mkdir -p $PD/diff
HB=$R/build/pkgenv/bin; MM=$MMDIR/mmhm; CONF=/software/team301/tRNAscan-SE/tRNAscan-SE.conf
read -r MFAM PFAM PLANT MAXLEN < <(env -i HOME=$HOME PYTHONNOUSERSITE=1 PYTHONPATH=$P/src_golden/src $HB/python -c \
  "from poa.pipeline.common import oatkdb; from poa.pipeline.denovo_annotation.rrna_nhmmer import PLANT_HMM, MAXLEN; print(oatkdb.fam_path('mito'), oatkdb.fam_path('pltd'), PLANT_HMM, MAXLEN)")
OWN=$MFAM; OTHER=$PFAM; [ "$ORG" = pltd ] && { OWN=$PFAM; OTHER=$MFAM; }
OUT=$PD/$GENOME.tsv; echo -e "genome\tcheck\tstatus\tref_lines\tmmhm_lines\tref_s\tmmhm_s\tref_rc\tmmhm_rc" > $OUT
run() { # run LABEL CMD... : time a command; prints 'rc seconds'
  local label=$1; shift
  /usr/bin/time -f '%e' -o $W/$label.time "$@" > $W/$label.stdout 2> $W/$label.stderr; local rc=$?
  echo "$rc $(tail -1 $W/$label.time)"
}
check() { # check NAME REF_TABLE MMHM_TABLE 'rc s' 'rc s'
  local name=$1 a=$2 b=$3; read -r rca ta <<< "$4"; read -r rcb tb <<< "$5"
  grep -v '^#' $a > $W/a.body 2>/dev/null; grep -v '^#' $b > $W/b.body 2>/dev/null
  local st=identical
  if [ "$rca" != 0 ] || [ "$rcb" != 0 ]; then st=failed; elif ! cmp -s $W/a.body $W/b.body; then st=differs; fi
  [ $st != identical ] && { cp $a $PD/diff/$GENOME.$name.ref 2>/dev/null; cp $b $PD/diff/$GENOME.$name.mmhm 2>/dev/null; for e in $W/*.stderr; do cp $e $PD/diff/$GENOME.$(basename $e) 2>/dev/null; done; }
  echo -e "$GENOME\t$name\t$st\t$(wc -l < $W/a.body)\t$(wc -l < $W/b.body)\t$ta\t$tb\t$rca\t$rcb" >> $OUT
}
for which in own other; do
  fam=$OWN; [ $which = other ] && fam=$OTHER
  a=$(run h_$which $HB/nhmmscan --cpu 1 --tblout $W/h_$which.tbl $fam $FASTA)
  b=$(run m_$which $MM nhmmscan --cpu 1 --tblout $W/m_$which.tbl $fam $FASTA)
  check nhmmscan_$which $W/h_$which.tbl $W/m_$which.tbl "$a" "$b"
done
a=$(run h_rrna $HB/nhmmer --cpu 1 -E 1e-5 --w_length $MAXLEN -o /dev/null --tblout $W/h_rrna.tbl $PLANT $FASTA)
b=$(run m_rrna $MM nhmmer --cpu 1 -E 1e-5 --w_length $MAXLEN -o /dev/null --tblout $W/m_rrna.tbl $PLANT $FASTA)
check nhmmer_rrna $W/h_rrna.tbl $W/m_rrna.tbl "$a" "$b"
# tRNAscan-SE writes into its working directory's temp space; give each run its own
a=$(cd $W && TMPDIR=$W run h_trna $HB/tRNAscan-SE -c $CONF -O -I --mid -Q --thread 1 $FASTA -j $W/h_trna.gff)
b=$(cd $W && TMPDIR=$W run m_trna $HB/tRNAscan-SE -c $MMDIR/tRNAscan-SE.mmhm.conf -O -I --mid -Q --thread 1 $FASTA -j $W/m_trna.gff)
check trnascan $W/h_trna.gff $W/m_trna.gff "$a" "$b"
if [ -x $MMDIR/mmhm-trnascan ]; then
  b=$(cd $W && run r_trna $MMDIR/mmhm-trnascan -c $CONF -O -I --mid -Q --thread 1 $FASTA -j $W/r_trna.gff)
  check mmhm_trnascan $W/h_trna.gff $W/r_trna.gff "$a" "$b"
fi
