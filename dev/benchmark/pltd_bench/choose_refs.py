"""choose_refs.py : for each test genome a reference for PGA's "close" mode (seed 34): a RefSeq plastome of the same
family but another genus, else of the same order; binomial species, 120-180 kb. -> refs.tsv (test accession, reference
accession, level, reference organism)"""
import random, pandas as pd
R = pd.read_csv("refseq_plastomes.tsv", sep="\t", dtype=str).merge(pd.read_csv("taxa.tsv", sep="\t", header=None, names=["taxid", "order", "family", "genus"], dtype=str), on="taxid")
R = R[R.organism.str.match(r"^[A-Z][a-z]+ [a-z][a-z-]+$") & R.length.astype(int).between(120000, 180000)]
S = pd.read_csv("test_set.tsv", sep="\t", dtype=str); rng = random.Random(34); rows = []
for t in S.itertuples():
    for level in ("family", "order"):
        c = R[(R[level] == getattr(t, level)) & (R.genus != t.genus)]
        if len(c):
            r = c.iloc[rng.randrange(len(c))]; rows.append((t.accession, r.accession, level, r.organism)); break
    else:
        rows.append((t.accession, "", "none", ""))
pd.DataFrame(rows, columns=["accession", "reference", "level", "ref_organism"]).to_csv("refs.tsv", sep="\t", index=False)
print(pd.Series([r[2] for r in rows]).value_counts().to_dict())
