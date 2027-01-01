#!/usr/bin/env bash
# mut_golden.sh TAG POA : the dataset steps that change data/ (linearize 05 promote, 06 reannotate, 07 restore),
# Python against `poa dataset`, on a farm of ~40 species copied from the plant_organellar_database and set up to reach
# every branch (mut_species.tsv, built by mut_farm.py). One farm is built in node-local scratch and copied twice; each
# side runs the same sequence on its own copy:
#   1 restore (plan)   2 promote --dry-run   3 promote   4 reannotate (3's log)   5 restore --apply
#   6 restore (plan)   7 promote (again: nothing left to do)
# After each step that writes meta/promotion_log_<timestamp>.tsv, the log is moved to steps/SIDE/N_step.log.tsv.
# Then the two farm trees are compared file for file (diff -r, symlinks as links), with one normalisation: an archive
# name made unique with a .<YYYYmmdd_HHMMSS> suffix reads .TIMESTAMP. stdout and the logs are compared byte for byte;
# stderr is kept but not compared (the Python prints pandas reprs). pathfinder (oatk) is the same binary for both.
# Keeps build/rustport/dataset_golden/TAG.tar.gz (steps/, the report, the files that differ or changed).
# Run as one job: bq -m 4G -n 1 -t 6h -J rpd_mut -- dev/rustport/dataset/mut_golden.sh TAG POA
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
# the Python poa, frozen (git archive of the commit in its COMMIT file): the working tree no longer has it
PYSRC=${PYSRC:-$P/src_dataset/src}
D=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organellar_database
TAG=${1:?tag}; POA=${2:?frozen poa binary}
OUT=$P/dataset_golden; mkdir -p "$OUT"
W=$(mktemp -d /tmp/rpd_mut.XXXXXX); trap 'rm -rf "$W"' EXIT
mkdir -p "$W/steps/py" "$W/steps/rs"
"$R/build/pkgenv/bin/python" "$R/dev/rustport/dataset/mut_farm.py" "$D" "$W/farm0" "$R/dev/rustport/dataset/mut_species.tsv"
cp -a "$W/farm0" "$W/py"; cp -a "$W/farm0" "$W/rs"
echo "[$(date +%T)] farm: $(find "$W/farm0" -type f | wc -l) files, $(du -sh "$W/farm0" | cut -f1)"
PIPE=$PYSRC/poa/pipeline/linearize/src
py() { env -i HOME="$HOME" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/tmp PLANT_ORGANELLE_DATA_ROOT="$W/py" \
         PYTHONPATH=$PYSRC PATH=$P/tools:$R/build/pkgenv/bin:/usr/bin:/bin "$R/build/pkgenv/bin/python" "$@"; }
rs() { env -i HOME="$HOME" TMPDIR=/tmp PLANT_ORGANELLE_DATA_ROOT="$W/rs" PATH=$R/build/pkgenv/bin:/usr/bin:/bin \
         "$POA" dataset "$@"; }
# step SIDE NAME CMD...: run in the side's root, stdout and stderr kept; a new promotion log moved beside them
step() {
  local side=$1 name=$2; shift 2
  local t0=$SECONDS s=$W/steps/$side
  echo "[$(date +%T)] $side $name started"
  (cd "$W/$side" && "$@") > "$s/$name.out" 2> "$s/$name.err" || { echo "$side $name failed"; tail "$s/$name.err"; exit 1; }
  local logs=("$W/$side"/meta/promotion_log_*.tsv)
  if [[ -e ${logs[0]} ]]; then
    (( ${#logs[@]} == 1 )) || { echo "$side $name: ${#logs[@]} promotion logs"; exit 1; }
    mv "${logs[0]}" "$s/$name.log.tsv"
  fi
  echo -e "$name\t$((SECONDS - t0))" >> "$s/times.tsv"
}
for side in py rs; do
  if [[ $side == py ]]; then
    run_restore() { py "$PIPE/07_restore_pathfinder.py" "$@"; }
    run_promote() { py "$PIPE/05_promote_resolve.py" "$@"; }
    run_reannotate() { py "$PIPE/06_reannotate_promoted.py" "$@"; }
  else
    run_restore() { rs restore "$@"; }
    run_promote() { rs promote "$@"; }
    run_reannotate() { rs reannotate "$@"; }
  fi
  step $side 1_restore_plan run_restore
  step $side 2_promote_dry run_promote --dry-run
  step $side 3_promote run_promote
  if [[ -e $W/steps/$side/3_promote.log.tsv ]]; then
    step $side 4_reannotate run_reannotate --promotion-log "$W/steps/$side/3_promote.log.tsv"
  fi
  step $side 5_restore_apply run_restore --apply
  step $side 6_restore_plan run_restore
  step $side 7_promote_again run_promote
done
# compare: archive names' timestamp suffixes normalised, in both trees
for side in py rs; do
  find "$W/$side" -depth -regextype posix-extended -regex '.*\.[0-9]{8}_[0-9]{6}' | while read -r f; do
    mv "$f" "${f%.*}.TIMESTAMP"; done
done
{
  echo "# trees (diff -r --no-dereference py rs)"
  (cd "$W" && diff -rq --no-dereference py rs) || true
  echo "# stdout and logs"
  for f in "$W"/steps/py/*.out "$W"/steps/py/*.log.tsv; do
    g=$W/steps/rs/${f##*/}
    if [[ ! -e $g ]]; then echo "ONLY_PY ${f##*/}"; elif ! cmp -s "$f" "$g"; then echo "DIFF ${f##*/}"; fi
  done
  for g in "$W"/steps/rs/*.out "$W"/steps/rs/*.log.tsv; do [[ -e $W/steps/py/${g##*/} ]] || echo "ONLY_RS ${g##*/}"; done
  echo "# what changed in the Python's farm (files new or different from the farm as built)"
  (cd "$W" && diff -rq --no-dereference farm0 py) || true
} > "$W/report.txt"
# keep the files that differ between the sides or changed from the farm, from both sides (text, small)
(cd "$W" && { diff -rq --no-dereference py rs; diff -rq --no-dereference farm0 py; diff -rq --no-dereference farm0 rs; } 2>/dev/null \
  | sed -nE 's/^Files (\S+) and (\S+) differ$/\1\n\2/p; s/^Only in ([^:]+): (.*)$/\1\/\2/p' \
  | grep -Ev '^farm0' | sort -u > keep.txt) || true
tar czf "$OUT/$TAG.tar.gz.tmp" -C "$W" steps report.txt keep.txt $(cd "$W" && cat keep.txt) && mv "$OUT/$TAG.tar.gz.tmp" "$OUT/$TAG.tar.gz"
cat "$W/report.txt"
echo "kept $OUT/$TAG.tar.gz ($(du -h "$OUT/$TAG.tar.gz" | cut -f1))"
