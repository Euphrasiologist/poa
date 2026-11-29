"""choose.py : one RefSeq plastome per angiosperm order (seed 34), from genera in none of poa's references nor in the
DToL dataset (exclude_genera.txt), binomial species only, 120-180 kb; Amborellales left out (PGA's reference). -> test_set.tsv"""
import random, re, pandas as pd
R = pd.read_csv("refseq_plastomes.tsv", sep="\t", dtype=str)
T = pd.read_csv("taxa.tsv", sep="\t", header=None, names=["taxid", "order", "family", "genus"], dtype=str)
ex = set(open("exclude_genera.txt").read().split())
d = R.merge(T, on="taxid")
d = d[d.genus.notna() & d.order.notna() & ~d.genus.isin(ex) & (d.order != "Amborellales")]
d = d[d.organism.str.match(r"^[A-Z][a-z]+ [a-z][a-z-]+$") & d.length.astype(int).between(120000, 180000)]
rng = random.Random(34); rows = []
for order, x in sorted(d.groupby("order")):
    rows.append(x.iloc[rng.randrange(len(x))])
S = pd.DataFrame(rows)[["accession", "organism", "order", "family", "genus", "length"]]
S.to_csv("test_set.tsv", sep="\t", index=False); print(len(S), "orders;", d.genus.nunique(), "eligible genera in", d.order.nunique(), "orders")
