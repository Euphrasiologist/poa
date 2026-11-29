"""three_genes.py OLD NEW : plastid petB, petD and rpl16 held out (build/rnaedit/pilot/TAG.pltd.genes.tsv, assess_pltd.py):
OLD's single-exon models against NEW's spliced ones, over the species where both have the gene with >= 90% RNA coverage -
RNA C-to-U sites found, calls in the RNA, genes aligned >= 99%, and how the RNA-edited protein reads."""
import sys, pandas as pd
H = "/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator/build/rnaedit/pilot"
old, new = sys.argv[1:3]; G = ["petB", "petD", "rpl16"]
a = pd.read_csv(f"{H}/{old}.pltd.genes.tsv", sep="\t"); b = pd.read_csv(f"{H}/{new}.pltd.genes.tsv", sep="\t")
a = a[a.gene.isin(G) & (a.kind == "single") & (a.covered >= 0.9)].drop_duplicates(["species", "gene"])
b = b[b.gene.isin(G) & (b.kind == "spliced") & (b.covered >= 0.9)].drop_duplicates(["species", "gene"])
m = a.merge(b, on=["species", "gene"], suffixes=("_old", "_new"))
print(f"{len(m)} species x gene with RNA over 90% in both ({m.species.nunique()} species)")
for g, x in [*m.groupby("gene"), ("all", m)]:
    f = lambda s: f"found {100 * x['right' + s].sum() / max(x['rna_CU' + s].sum(), 1):.0f}% of {int(x['rna_CU' + s].sum())}, calls in RNA {100 * x['right' + s].sum() / max(x['called' + s].sum(), 1):.0f}% ({int(x['right' + s].sum())}/{int(x['called' + s].sum())}), aligned 99% {int((x['frac' + s] >= 0.99).sum())}, protein ok {int((x['rna_protein' + s] == 'ok').sum())}"
    print(f"  {g:5} n={len(x):3} | single-exon ({old}): {f('_old')}\n  {'':5}       | spliced ({new}):     {f('_new')}")
