"""make_cases.py : the golden case list (build/rustport/cases.tsv) and the genome list for the mmhm parity checks
(build/rustport/genomes.tsv). DToL species are sampled by lineage (seed 2026) from the dataset run's lineage calls."""
import glob, random
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
B = REPO / "build"; OUT = B / "rustport"; OUT.mkdir(parents=True, exist_ok=True)
D = Path("/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organellar_database/data")
QUOTA = {"angiosperm": 40, "moss": 15, "liverwort": 10, "fern": 12, "horsetail": 9, "lycophyte": 6}
N_UNEDITED = 8  # of the angiosperm-lineage quota: species that do not follow the editing sites (gymnosperms, hornworts...)

cases = []  # case, kind, mito, mito_gfa, pltd, pltd_gfa, extra
T = REPO / "tests/data"
m = T / "mito/Arabidopsis_thaliana/Arabidopsis_thaliana.mito"
p = T / "plastid/Arabidopsis_thaliana/Arabidopsis_thaliana.k1001.s31.c100.pltd"
cases.append(("arab_smoke", "smoke", f"{m}.ctg.fasta.gz", f"{m}.gfa.gz", f"{p}.ctg.fasta.gz", f"{p}.gfa.gz", ""))
for s in (B / "rnaedit/pilot/ang_all.list").read_text().split():
    cases.append((f"rsm_{s}", "refseq_mito", str(B / f"rnaedit/extra_genomes/{s}.fasta"), "", "", "", ""))
for a in pd.read_csv(B / "pltd_bench/test_set.tsv", sep="\t").accession:
    cases.append((f"rsp_{a.replace('.', '_')}", "refseq_pltd", "", "", str(B / f"pltd_bench/fa/{a}.fasta"), "", ""))

lin = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(str(B / "ts033/root_w7full_c*/analysis/editing/results/lineage.tsv")))])
lin = lin.drop_duplicates("species").set_index("species")

def files(sp):
    g = lambda o, pat: sorted(glob.glob(str(D / o / sp / pat)))  # noqa: E731
    mf, mg, pf, pg = g("mito", "*.mito.ctg.fasta"), g("mito", "*.mito.gfa"), g("plastid", "*.pltd.ctg.fasta"), g("plastid", "*.pltd.gfa")
    return (mf[0], mg[0], pf[0], pg[0]) if mf and mg and pf and pg else None

rng = random.Random(2026); picked = []
for lineage, n in QUOTA.items():
    pool = sorted(s for s in lin.index[lin.lineage == lineage] if files(s))
    if lineage == "angiosperm":
        unedited = sorted(s for s in pool if lin.loc[s, "edit_sites"] != "yes")
        take = rng.sample(unedited, min(N_UNEDITED, len(unedited)))
        rest = sorted(set(pool) - set(take))
        take += rng.sample(rest, min(n - len(take), len(rest)))
    else:
        take = rng.sample(pool, min(n, len(pool)))
    picked += [(s, lineage) for s in sorted(take)]
for s, lineage in picked:
    mf, mg, pf, pg = files(s)
    cases.append((f"dtol_{s}", f"dtol_graph_{lineage}", mf, mg, pf, pg, ""))
sub = rng.sample(picked, 20)
for s, lineage in sorted(sub):
    mf, mg, pf, pg = files(s)
    cases.append((f"dtolfa_{s}", f"dtol_fasta_{lineage}", mf, "", pf, "", ""))
for s, lineage in sorted(rng.sample(picked, 10)):
    mf, mg, pf, pg = files(s)
    cases.append((f"dtolx_{s}", f"dtol_transfer_{lineage}", mf, mg, pf, pg, "--cross-search --cross-align"))

C = pd.DataFrame(cases, columns=["case", "kind", "mito", "mito_gfa", "pltd", "pltd_gfa", "extra"])
C.to_csv(OUT / "cases.tsv", sep="\t", index=False)
# genomes for the parity checks: every distinct contig FASTA, with its organelle
G = pd.concat([C[C.mito != ""][["case", "mito"]].rename(columns={"mito": "fasta"}).assign(organelle="mito"),
               C[C.pltd != ""][["case", "pltd"]].rename(columns={"pltd": "fasta"}).assign(organelle="pltd")])
G = G.drop_duplicates("fasta")
G["genome"] = G.case.str.replace(r"^(dtolfa_|dtolx_)", "dtol_", regex=True) + "." + G.organelle
G[["genome", "organelle", "fasta"]].to_csv(OUT / "genomes.tsv", sep="\t", index=False)
print(C.kind.str.replace(r"_(angiosperm|moss|liverwort|fern|horsetail|lycophyte)$", "", regex=True).value_counts().to_string())
print("DToL by lineage:", pd.Series([l for _, l in picked]).value_counts().to_dict())
print(len(C), "cases;", len(G), "genomes for the parity checks")
