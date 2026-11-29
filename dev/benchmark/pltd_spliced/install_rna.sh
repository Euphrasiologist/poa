#!/bin/bash
# install_rna.sh SEED : RNA-edited loci of plastid petB, petD and rpl16 from the seed runs (build/rnaedit/pilot/SEED, made
# by seed.sh with the interim RefSeq templates) and the 111 angiosperms' plastid pileups (rna_refs.py, C-to-U only, as
# the angiosperm references of 24 Nov: build/rnaedit/pilot/rna_refs_run3.sh), into build/rnaedit/stage/angio_pltd_SEED;
# then those three genes' loci alone merged into the package's trans_splicing/reference/plastid/raw_rna/ (every other
# gene's references as shipped) and their templates rebuilt (introns.tsv from the RefSeq plastomes).
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; H=$R/build/rnaedit; P=$R/build/pltd_spliced; SEED=$1
E="env -i HOME=$HOME PYTHONNOUSERSITE=1 TMPDIR=/tmp PYTHONPATH=$R/src PATH=$P/../pltd_bench/tools035:$R/build/pkgenv/bin:/usr/bin:/bin"
cd $H
$E USE_DATASET=1 RNA_REVERSE=0 RNA_MIN_ALIGNED=0.95 python rna_refs.py pltd $SEED stage/angio_pltd_$SEED $(cat pilot/ang_rna_final.list) > $P/rna_refs.$SEED.log 2>&1
tail -n 30 $P/rna_refs.$SEED.log | cut -c1-200
$E python - $H/stage/angio_pltd_$SEED/raw_rna $R/src/poa/pipeline/trans_splicing/reference/plastid/raw_rna <<'PY'
import csv, sys
from pathlib import Path
src, dst = Path(sys.argv[1]), Path(sys.argv[2]); G = {"petB", "petD", "rpl16"}
def records(path):
    out, name = [], None
    for line in open(path):
        if line.startswith(">"): out.append([line, ""]); continue
        out[-1][1] += line
    return out
n = 0
# the package's own records of the three first (rerunnable), then the stage's
for f in sorted(dst.glob("RNA_*.fasta")):
    keep = [r for r in records(f) if r[0][1:].split("|")[1] not in G]
    f.write_text("".join(h + s for h, s in keep))
for f in sorted(src.glob("RNA_*.fasta")):
    add = [r for r in records(f) if r[0][1:].split("|")[1] in G]
    if add:
        with open(dst / f.name, "a") as fh: fh.write("".join(h + s for h, s in add))
        n += len(add)
rows = [r for r in csv.DictReader(open(dst / "junctions.tsv"), delimiter="\t") if r["gene"] not in G]
cols = list(rows[0].keys()) if rows else None
new = [r for r in csv.DictReader(open(src / "junctions.tsv"), delimiter="\t") if r["gene"] in G]
cols = cols or list(new[0].keys())
with open(dst / "junctions.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows + new)
loci = {(r["accession"], r["gene"]) for r in new}
print(f"merged {n} exon records, {len(loci)} loci:", {g: sum(1 for a, gg in loci if gg == g) for g in sorted(G)})
PY
W=/tmp/ptpl_$$; mkdir -p $W
$E PLANT_ORGANELLE_DATA_ROOT=$W python $R/src/poa/pipeline/trans_splicing/src/00_build_exon_profiles.py --lineage angiosperm --organelle pltd --genes petB petD rpl16 > $P/final_build.$SEED.log 2>&1
rm -rf $W
grep -h 'canonical exon count\|introns bounded\|RefSeq plastomes\|training seqs' $P/final_build.$SEED.log | cut -c1-160
