#!/usr/bin/env bash
# resolve_golden.sh TAG POA [THREADS] : `poa dataset resolve-one` against the Python's _resolve_one.sh (linearize 03's
# per-target worker: gfatk fasta, minimap2 -a -x map-hifi | samtools fasta -F 0x904 | gzip, GraphAligner, gfatk
# resolve) on read subsets: the first N reads of a species' first read file (meta/file.txt), so a run takes minutes,
# not the hour a whole read set takes. Both sides use minimap2 2.31 and samtools 1.24 (build/pkgenv), GraphAligner
# 1.0.19 (its default path) and gfatk 0.9.0 (the binary for the Python; the library, in the binary, for poa).
# Compared byte for byte: segs.fasta, the recruited reads (decompressed), extract.log, resolve.version. The GAF only
# sorted (GraphAligner writes reads in the order its threads finish). resolve.fasta: poa's against the Python's, and
# poa's against the gfatk 0.9.0 binary run on poa's own GAF (the same input, so any difference is the library's).
# Keeps build/rustport/dataset_golden/TAG.tar.gz. Run as one job:
#   bq -m 8G -n 4 -t 3h -J rpd_res -- dev/rustport/dataset/resolve_golden.sh TAG POA 4
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
# the Python poa, frozen (git archive of the commit in its COMMIT file): the working tree no longer has it
PYSRC=${PYSRC:-$P/src_dataset/src}
D=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organellar_database
TAG=${1:?tag}; POA=${2:?frozen poa binary}; T=${3:-4}
MMFT=$(command -v mmft)
OUT=$P/dataset_golden; mkdir -p "$OUT"
W=$(mktemp -d /tmp/rpd_res.XXXXXX); trap 'rm -rf "$W"' EXIT
mkdir -p "$W/reads" "$W/cross"
# species organelle reads
CASES=("Carlina_vulgaris pltd 60000" "Mertensia_maritima mito 200000")
for c in "${CASES[@]}"; do
  read -r sp org n <<< "$c"
  f=$(awk -F'\t' -v s="$sp" '$1==s {print $2; exit}' "$D/meta/file.txt")
  "$MMFT" head --quiet -n "$n" "$f" -o "$W/reads/$sp.fasta.gz"
  printf '%s\t%s\n' "$sp" "$W/reads/$sp.fasta.gz" >> "$W/meta.tsv"
done
dir() { [[ $1 == pltd ]] && echo plastid || echo mito; }
report=$W/report.txt
for c in "${CASES[@]}"; do
  read -r sp org n <<< "$c"
  gfa=$(ls "$D/data/$(dir "$org")/$sp/"*."$org".gfa | head -1)
  t0=$SECONDS
  env -i HOME="$HOME" TMPDIR=/tmp PATH=$P/tools:$R/build/pkgenv/bin:/usr/bin:/bin \
    bash "$PYSRC/poa/pipeline/linearize/src/_resolve_one.sh" "$sp" "$org" "$gfa" "$W/meta.tsv" "$W/py/work" "$W/py/results" "$T" \
    > "$W/py.$sp.$org.out" 2> "$W/py.$sp.$org.err" || echo "python failed on $sp $org" >> "$report"
  t1=$SECONDS
  env -i HOME="$HOME" TMPDIR=/tmp PATH=$R/build/pkgenv/bin:/usr/bin:/bin \
    "$POA" dataset resolve-one "$sp" "$org" "$gfa" --meta "$W/meta.tsv" --work-dir "$W/rs/work" --results-dir "$W/rs/results" \
    --threads "$T" > "$W/rs.$sp.$org.out" 2> "$W/rs.$sp.$org.err" || echo "poa failed on $sp $org" >> "$report"
  t2=$SECONDS
  "$P/tools/gfatk" resolve --gaf "$W/rs/work/$sp.$org.gaf" "$gfa" > "$W/cross/$sp.resolve.fasta" 2> "$W/cross/$sp.resolve.log" || true
  {
    echo "# $sp $org ($n reads): python $((t1 - t0)) s, poa $((t2 - t1)) s"
    pw=$W/py/work/$sp.$org; rw=$W/rs/work/$sp.$org
    same() { if cmp -s "$2" "$3"; then echo "same  $1"; else echo "DIFF  $1"; fi; }
    same segs.fasta "$pw.segs.fasta" "$rw.segs.fasta"
    if cmp -s <(zcat "$pw.recruited.fasta.gz") <(zcat "$rw.recruited.fasta.gz"); then echo "same  recruited reads ($(zcat "$rw.recruited.fasta.gz" | grep -c '^>'))"; else echo "DIFF  recruited reads"; fi
    same extract.log "$pw.extract.log" "$rw.extract.log"
    if cmp -s <(sort "$pw.gaf") <(sort "$rw.gaf"); then echo "same  gaf, sorted ($(wc -l < "$rw.gaf") lines)"; else echo "DIFF  gaf, sorted"; fi
    same resolve.fasta "$W/py/results/$org/$sp.resolve.fasta" "$W/rs/results/$org/$sp.resolve.fasta"
    same "resolve.fasta vs gfatk 0.9.0 on poa's GAF" "$W/cross/$sp.resolve.fasta" "$W/rs/results/$org/$sp.resolve.fasta"
    same resolve.version "$W/py/results/$org/$sp.resolve.version" "$W/rs/results/$org/$sp.resolve.version"
    echo "  circuits: python $(grep -c '_circuit' "$W/py/results/$org/$sp.resolve.fasta" || true), poa $(grep -c '_circuit' "$W/rs/results/$org/$sp.resolve.fasta" || true)"
  } >> "$report"
done
tar czf "$OUT/$TAG.tar.gz.tmp" -C "$W" report.txt meta.tsv py rs cross $(cd "$W" && ls ./*.out ./*.err) && mv "$OUT/$TAG.tar.gz.tmp" "$OUT/$TAG.tar.gz"
cat "$report"
echo "kept $OUT/$TAG.tar.gz ($(du -h "$OUT/$TAG.tar.gz" | cut -f1))"
