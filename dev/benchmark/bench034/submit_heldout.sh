#!/bin/bash
# submit_heldout.sh : the angiosperm held-out runs (genus held out; cv.py patched to poa 0.3.4) on the release tools
# (rel034/bin), as the 24 Nov J runs: the 19 RefSeq mitogenomes (gb, seed ang_gb3) in 5 chunks and the 111 dataset
# angiosperms with RNA (ds, seed ang_rna3) in 28, at poa's editing-site costs (1.5 known, 10 novel). Tags ang_gR34, ang_rR34.
set -uo pipefail
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator/build/rnaedit; cd $H
T=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator/build/bench034/chunks; rm -rf $T; mkdir -p $T
python3 - $T <<'PY'
import sys
T=sys.argv[1]
for name, path, n in (("gb","pilot/ang_all.list",5),("ds","pilot/ang_rna_final.list",28)):
    sp=[l.strip() for l in open(path) if l.strip()]; by={}
    for s in sp: by.setdefault(s.split("_")[0], []).append(s)
    chunks=[[] for _ in range(n)]
    for g in sorted(by, key=lambda g: -len(by[g])): min(chunks, key=len).extend(by[g])
    for i,c in enumerate(chunks): open(f"{T}/{name}.{i:02d}","w").write(" ".join(c)+"\n")
PY
rm -rf pilot/ang_gR34 pilot/ang_rR34; ids=""
for f in $T/gb.*; do ids="$ids $(bq -m 8G -n 1 -t 6h -J ang_gR34 -- env BIN=rel034 KN=1.5 NV=10 bash pilot/cv_sites3.sh gb ang_gb3 ang_gR34 $(cat $f))"; done
for f in $T/ds.*; do ids="$ids $(bq -m 8G -n 1 -t 6h -J ang_rR34 -- env BIN=rel034 KN=1.5 NV=10 bash pilot/cv_sites3.sh ds ang_rna3 ang_rR34 $(cat $f))"; done
echo $ids
