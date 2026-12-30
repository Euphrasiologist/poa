"""compare.py DIR_A DIR_B : compare two sets of golden manifests (CASE.md5 from run_case.sh): cases compared, cases
that differ, and per differing case the files that differ or exist on one side only.

One normalisation, for the files in ORDER_FREE only: orfedit 0.2.2's scan-batch groups its manifest rows by FASTA in
a HashMap (src/main.rs:248) and writes the groups in the map's order, which is seeded afresh in every process. A run
with both organelles thus writes its mito and plastid blocks either way round, while the order within a block is the
manifest's. Such a file is compared again from the outputs (CASE.tar.gz) with its rows stably sorted by organelle,
which maps every block order to the same table and leaves any other difference standing."""
import sys, tarfile
from pathlib import Path

ORDER_FREE = {"tables/edited_gene_calls.tsv", "tables/predicted_edits.tsv", "tables/frameshifts.tsv"}

a, b = Path(sys.argv[1]), Path(sys.argv[2])
def load(p):
    return dict(line.rstrip("\n").split("\t", 1) for line in p.read_text().splitlines() if line)

def canonical(tarball, name):
    with tarfile.open(tarball) as t:
        lines = t.extractfile(f"out/{name}").read().decode().splitlines(keepends=True)
    if not lines:
        return lines
    col = lines[0].rstrip("\n").split("\t").index("organelle")
    return lines[:1] + sorted(lines[1:], key=lambda r: r.split("\t")[col])

n = same = reordered = 0; missing = []; diffs = {}
for fa in sorted(a.glob("*.md5")):
    fb = b / fa.name
    if not fb.exists():
        missing.append(fa.stem); continue
    n += 1; A, B = load(fa), load(fb)
    bad = sorted(k for k in set(A) | set(B) if A.get(k) != B.get(k))
    order_only = [k for k in bad if k in ORDER_FREE and k in A and k in B]
    if order_only:
        ta, tb = a / f"{fa.stem}.tar.gz", b / f"{fa.stem}.tar.gz"
        ok = {k for k in order_only if canonical(ta, k) == canonical(tb, k)}
        bad = [k for k in bad if k not in ok]
    if bad:
        diffs[fa.stem] = bad
    elif order_only:
        reordered += 1
    else:
        same += 1
print(f"{n} cases compared: {same} identical, {reordered} identical but for orfedit's block order, {len(diffs)} differ"
      + (f", {len(missing)} missing in {b}" if missing else ""))
for case, bad in diffs.items():
    print(f"  {case}: {', '.join(bad[:8])}{' ...' if len(bad) > 8 else ''}")
sys.exit(1 if diffs or missing else 0)
