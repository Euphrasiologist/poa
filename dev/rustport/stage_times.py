"""stage_times.py OUT.tsv TAG... : per-case stage times and peak memory from golden/TAG/CASE.tar.gz (the `[poa] STAGE
... done (Ns)` lines of the run's stderr, and `out/time`, which holds `%e %M`), then a summary per tag.

OUT.tsv columns: tag, case, nhmmscan, trnascan, rrna, combined_gff + gene_calls (both rounds), editing,
trans_splicing, wall seconds, peak RSS in KB. Stage times are whole seconds as poa prints them, so sums over many cases are rough."""
import re, sys, tarfile
from pathlib import Path

GOLDEN = Path(__file__).resolve().parents[2] / "build/rustport/golden"
STAGE = re.compile(r"^\[poa\] (\w+) \.\.\. done \((\d+)s\)", re.M)
GROUPS = [("nhmmscan",), ("trnascan",), ("rrna",), ("combined_gff", "gene_calls"), ("editing",), ("trans_splicing",)]

out, tags = Path(sys.argv[1]), sys.argv[2:]
rows = []
for tag in tags:
    for tb in sorted((GOLDEN / tag).glob("*.tar.gz")):
        with tarfile.open(tb) as t:
            err = t.extractfile("out/stderr").read().decode(errors="replace")
            wall, rss = t.extractfile("out/time").read().decode().split()[:2]
        secs = {}
        for name, s in STAGE.findall(err):
            secs[name] = secs.get(name, 0) + int(s)
        rows.append([tag, tb.name[: -len(".tar.gz")]] + [sum(secs.get(n, 0) for n in g) for g in GROUPS]
                    + [float(wall), int(rss)])
out.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))

print("set\tcases\tnhmmscan\ttrnascan\trrna\tcomb+calls\tediting\tsplicing\twall\tmedian_rss_MB\tmax_rss_MB")
for tag in tags:
    rs = [r for r in rows if r[0] == tag]
    rss = sorted(r[9] / 1024 for r in rs)
    sums = [sum(r[i] for r in rs) for i in range(2, 9)]
    print("\t".join([tag, str(len(rs))] + [f"{x:.0f}" for x in sums] + [f"{rss[len(rss) // 2]:.0f}", f"{rss[-1]:.0f}"]))
