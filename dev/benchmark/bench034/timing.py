"""timing.py : poa 0.3.4's /usr/bin/time -v reports (time/b034_t1.NAME.txt, from run_poa.sh) beside PMGA's runtime.tsv
(build/pmga, dataset 1), one row per genome, into timing.tsv. Run from build/."""
import re, pandas as pd
from pathlib import Path
B = Path("bench034"); rows = []
pm = pd.read_csv("pmga/runtime.tsv", sep="\t"); pm = pm[pm.dataset == 1].set_index("name")
def secs(s):
    p = [float(x) for x in s.split(":")]; return p[0] * 60 + p[1] if len(p) == 2 else p[0] * 3600 + p[1] * 60 + p[2]
for l in open(B / "genomes.tsv"):
    s, f, st = l.rstrip("\n").split("\t"); t = (B / "time" / f"b034_t1.{s}.txt").read_text(); n = s.replace("_refseq", "")
    w = re.search(r"Elapsed \(wall clock\) time.*: (\S+)", t).group(1); m = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t).group(1)) / 1e6
    ex = int(re.search(r"Exit status: (\d+)", t).group(1)); have = n in pm.index
    rows.append(dict(name=n, set=st, poa_s=secs(w), poa_gb=m, exit=ex, pmga_s=secs(pm.loc[n, "wall_clock"]) if have else None,
                     pmga_gb=pm.loc[n, "max_rss_GB"] if have else None, bp=pm.loc[n, "bp"] if have else None))
pd.DataFrame(rows).to_csv(B / "timing.tsv", sep="\t", index=False)
