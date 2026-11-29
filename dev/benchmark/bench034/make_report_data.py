"""make_report_data.py : the tables of reports/benchmark_0.3.4.typ, from the benchmark runs' outputs (build/bench034,
build/rnaedit/pilot, build/rnaedit/ends, build/exon_impl, build/recall), into reports/data/bench034/*.tsv, plus
numbers.typ with the figures the prose quotes. Run from anywhere with python3 (pandas)."""
import re, sys
from pathlib import Path
import pandas as pd

R = Path("/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator")
B, P = R / "build/bench034", R / "build/rnaedit/pilot"
OUT = R / "reports/data/bench034"; OUT.mkdir(parents=True, exist_ok=True)
NUM = {}  # name -> value for numbers.typ


def log_lines(path):
    """An LSF log's own output (the LSF report after 'Sender:' cut)."""
    text = Path(path).read_text()
    return text.split("\nSender:")[0].splitlines()


def latest(pattern):
    hits = sorted(Path(pattern).parent.glob(Path(pattern).name), key=lambda p: p.stat().st_mtime)
    if not hits:
        sys.exit(f"nothing matches {pattern}")
    return hits[-1]


def save(name, df):
    df.to_csv(OUT / f"{name}.tsv", sep="\t", index=False)
    print(f"== {name}\n{df.to_string(index=False)}\n")


# ---------------------------------------------------------------- the scorers' totals (score_pmga.sh logs)
MODELS = re.compile(r"(\S+): (\d+) genomes, (\d+) annotated CDS, (\d+) exons \| exons placed within 3 bp (\d+) \| CDS with every exon placed (\d+) "
                    r"\(spliced (\d+)/(\d+), single-exon (\d+)/(\d+)\) \| allowing start/stop choice (\d+) \| exact to the base (\d+) \| not called (\d+)")
EDITS = re.compile(r"(\S+) TOTAL: edited codons (\d+), found (\d+) \((\d+)%\); calls in annotated CDS (\d+), right (\d+) \((\d+)%\)")
PROTS = re.compile(r"(\S+) TOTAL: (\d+) CDS; identical (\d+); same length (\d+): edited residues (\d+), found (\d+), wrong (\d+); not called (\d+)")


def scores(job, where=B / "logs"):
    """{label: parsed totals} from the score_pmga.sh log of job name `job`."""
    out = {}
    for line in log_lines(latest(str(where / f"{job}.*.out"))):
        for kind, rx in (("models", MODELS), ("edits", EDITS), ("prots", PROTS)):
            m = rx.match(line.strip())
            if m:
                out.setdefault(m.group(1), {})[kind] = [int(x) if x.isdigit() else x for x in m.groups()[1:]]
    return out


S = {}
for job in ("sc034_pmga", "sc034_ship", "sc034_held", "sc034_nov26"):
    try:
        S.update(scores(job))
    except SystemExit as e:
        print(f"(skipped {job}: {e})")
# PMGA's proteins again after prot_score.py learnt its spliced-protein headers (gene_join{...}), 28 Nov
for label, d in scores("sc034_pprot", R / "build/rnaedit/logs").items():
    S.setdefault(label, {}).update(d)
ROWS = [("PMGA (dataset 1)", "pmga034"), ("poa 0.3.4, references as shipped", "b034_ship"),
        ("poa 0.3.4, genus held out", "gR34"), ("poa, 24 November, genus held out", "nov26")]
ROWS = [(n, t) for n, t in ROWS if f"{t}_p10" in S]

rows = []
for name, t in ROWS:
    m = S[f"{t}_p10"]["models"]  # genomes cds exons placed every spliced nsp single nsingle startstop exact notcalled
    rows.append({"": name, "exons placed (of 566)": m[3], "spliced CDS (of 88)": m[5], "single-exon CDS (of 245)": m[7],
                 "all CDS (of 333)": m[4], "allowing start/stop choice": m[9], "exact to the base": m[10], "not called": m[11]})
save("structure", pd.DataFrame(rows))
rows = []
for name, t in ROWS:
    e = S[f"{t}_p5"]["edits"]  # codons found found% calls right right%
    rows.append({"": name, "edited codons": e[0], "found": e[1], "found %": e[2], "calls in annotated CDS": e[3], "calls right": e[4], "right %": e[5]})
save("edits", pd.DataFrame(rows))
rows = []
for name, t in ROWS:
    p = S[f"{t}_p5"].get("prots")
    if p:  # cds identical samelen edited found wrong notcalled
        rows.append({"": name, "annotated CDS": p[0], "protein identical": p[1], "same length": p[2], "edited residues in those": p[3],
                     "edits applied": p[4], "other residues differing": p[5], "not called": p[6]})
save("proteins", pd.DataFrame(rows))
rows = []
for name, t in ROWS[1:]:
    m, e = S.get(f"{t}_p19", {}).get("models"), S.get(f"{t}_p19", {}).get("edits")
    if m and e:
        rows.append({"": name, "exons placed (of 1,098)": m[3], "spliced CDS (of 171)": m[5], "single-exon CDS (of 484)": m[7], "all CDS (of 655)": m[4],
                     "allowing start/stop choice": m[9], "exact to the base": m[10], "edits found": f"{e[2]}%", "calls right": f"{e[5]}%"})
save("refseq19", pd.DataFrame(rows))

# ---------------------------------------------------------------- against RNA-seq, the five assemblies (assess.py logs)
ASSESS = re.compile(r"(\S+) (single|spliced): (\d+) genes covered >= 90% in (\d+) species; aligned >= 99%: (\d+); frameshift genes: (\d+); "
                    r"RNA C>U (\d+) U>C (\d+); called (\d+) right (\d+) -> found \d+%, right \d+%; RNA protein ok (\d+)")


def assess(tag, log=None):
    d = {}
    for line in Path(log or P / f"assess.{tag}.log").read_text().splitlines():
        m = ASSESS.match(line.strip())
        if m:
            d[m.group(2)] = [int(x) for x in m.groups()[2:]]  # genes species aligned fs CU UC called right ok
    return d


rows = []
for name, t in (("PMGA with Deepred-mt", "pmga_as"), ("poa 0.3.4, references as shipped", "b034_t1"),
                ("poa 0.3.4, genus held out", "ang_rR34_p5"), ("poa, 24 November, genus held out", "ang_rJ_p5")):
    if not (P / f"assess.{t}.log").exists():
        continue
    a = assess(t); tot = [sum(a[k][i] for k in a) for i in range(9)]
    I = pd.read_csv(P / f"{t}.introns.tsv", sep="\t").fillna("")
    shown = I[I.reads > 0]; pred = shown[(shown.predicted != "") & ~shown.predicted.str.startswith("near")]
    rna = tot[4] + tot[5]
    rows.append({"": name, "genes with RNA over 90% of the CDS": tot[0], "CDS reads cleanly once edited": tot[8], "introns the RNA shows": len(shown),
                 "of them predicted": len(pred), "edits in the RNA": rna, "edits called": tot[6], "calls in the RNA": tot[7],
                 "found %": round(100 * tot[7] / rna), "right %": round(100 * tot[7] / tot[6])})
save("rna", pd.DataFrame(rows))
_r = {r[""]: r for r in rows}
for key, name in (("rna_pmga", "PMGA with Deepred-mt"), ("rna_held", "poa 0.3.4, genus held out")):
    if name in _r:
        x = _r[name]; NUM.update({f"{key}_found": x["found %"], f"{key}_right": x["right %"], f"{key}_calls": x["edits called"],
                                  f"{key}_wrong": x["edits called"] - x["calls in the RNA"]})

# ---------------------------------------------------------------- run time and memory (run_poa.sh, PMGA's runtime.tsv)
T = pd.read_csv(B / "timing.tsv", sep="\t"); T = T[T.pmga_s.notna()]
fmt = lambda s: f"{s / 60:.1f} min" if s >= 90 else f"{s:.0f} s"  # noqa: E731
rows = []
for name, x in (("ten RefSeq mitogenomes", T[T.set == "refseq"]), ("twelve Darwin Tree of Life assemblies", T[T.set == "dtol"]), ("all 22", T)):
    rows.append({"": name, "PMGA, median (range)": f"{fmt(x.pmga_s.median())} ({fmt(x.pmga_s.min())} to {fmt(x.pmga_s.max())})",
                 "poa, median (range)": f"{fmt(x.poa_s.median())} ({fmt(x.poa_s.min())} to {fmt(x.poa_s.max())})",
                 "PMGA, peak memory": f"{x.pmga_gb.max():.1f} GB", "poa, peak memory": f"{x.poa_gb.max():.1f} GB",
                 "total, PMGA / poa": f"{x.pmga_s.sum() / 60:.0f} / {x.poa_s.sum() / 60:.0f} min"})
save("timing", pd.DataFrame(rows))
NUM.update(time_ratio=f"{(T.pmga_s / T.poa_s).median():.0f}", poa_median_s=f"{T.poa_s.median():.0f}", pmga_median_min=f"{T.pmga_s.median() / 60:.1f}",
           poa_max_gb=f"{T.poa_gb.max():.1f}", pmga_gb=f"{T.pmga_gb.max():.2f}", largest_poa_s=f"{T.poa_s.max():.0f}", largest_pmga_min=f"{T.pmga_s.max() / 60:.0f}")

# ---------------------------------------------------------------- plastid-derived genes (run_transfer.sh, PMGA dataset 2)
def pmga_mrna(path):
    names = []
    for line in open(path):
        if line.startswith("##FASTA"):
            break
        f = line.split("\t")
        if len(f) == 9 and f[2] == "mRNA":
            a = dict(x.split("=", 1) for x in f[8].strip().split(";") if "=" in x); names.append(a.get("Name", ""))
    return names


from collections import Counter  # noqa: E402
rows = []
for sp in ("Liriodendron_tulipifera", "Arabidopsis_thaliana"):
    t = pd.read_csv(B / f"transfer/{sp}/tables/organelle_transfers.tsv", sep="\t"); m = t[t.organelle == "mito"]
    cs = m[m.method == "cross_search"]; ca = m[m.method == "cross_align"]; prot = cs[~cs.name.str.match(r"^(trn|rrn)")]
    pm = sorted((Counter(pmga_mrna(R / f"build/pmga/out_ds2/{sp}/{sp}.gff")) - Counter(pmga_mrna(R / f"build/pmga/out/{sp}/{sp}.gff"))).elements())
    found = [g for g in pm if g.lower() in set(cs.name.str.lower())]
    rows.append({"": sp.replace("_", " "), "PMGA dataset 2: plastid protein genes added": len(pm), "poa: plastid protein genes": prot.name.nunique(),
                 "of PMGA's, found by poa": f"{len(found)} of {len(pm)}", "poa: plastid tRNA and rRNA genes": cs.name.nunique() - prot.name.nunique(),
                 "poa: shared stretches (bp)": f"{len(ca)} ({int(ca.aligned_bp.sum()):,})"})
    if sp.startswith("Lirio"):
        NUM.update(lirio_pmga=len(pm), lirio_found=len(found), lirio_poa_prot=prot.name.nunique(), lirio_pmga_genes=", ".join(pm))
save("transfers", pd.DataFrame(rows))

# ---------------------------------------------------------------- the 111 angiosperms with RNA (heldout_table2.py)
if (B / "heldout_angio.tsv").exists():
    save("heldout_angio", pd.read_csv(B / "heldout_angio.tsv", sep="\t").rename(columns={"Unnamed: 0": ""}).fillna(""))

# ---------------------------------------------------------------- fern, horsetail, clubmoss held out (remeasure034.sh)
PLTD = re.compile(r"(\S+) pltd (single|spliced): (\d+) of (\d+) genes covered >= 90% in (\d+) species; aligned >= 99%: (\d+); frameshift genes: (\d+); "
                  r"RNA C>U (\d+) U>C (\d+); called (\d+) right (\d+) .*; RNA protein ok (\d+); over-extended (\d+)")
rows = []
for lin, t in (("fern", "fern_cv034"), ("horsetail", "hs_cv034"), ("clubmoss", "ly_cv034")):
    if not (P / f"assess.{t}.log").exists():
        continue
    a = assess(t)
    for kind in ("single", "spliced"):
        if kind in a:
            g, _, al, fs, cu, uc, called, right, _ = a[kind]
            rows.append({"lineage": lin, "genes": f"mitochondrial {'single-exon' if kind == 'single' else 'spliced'}", "with RNA over 90%": g,
                         "aligned 99%": al, "RNA edits": f"{cu + uc:,}", "found %": round(100 * right / max(cu + uc, 1)), "right %": round(100 * right / max(called, 1)),
                         "past a never-edited stop": ""})
    for line in (P / f"assess_pltd.{t}.log").read_text().splitlines():
        m = PLTD.match(line.strip())
        if m:
            v = [int(x) for x in m.groups()[2:]]  # cov of species aligned fs CU UC called right ok over
            rows.append({"lineage": lin, "genes": f"plastid {'single-exon' if m.group(2) == 'single' else 'spliced'}", "with RNA over 90%": v[0],
                         "aligned 99%": v[3], "RNA edits": f"{v[5] + v[6]:,}", "found %": round(100 * v[8] / max(v[5] + v[6], 1)),
                         "right %": round(100 * v[8] / max(v[7], 1)), "past a never-edited stop": v[10]})
if rows:
    L = pd.DataFrame(rows); save("lineages", L)

# ---------------------------------------------------------------- held-out exon placement (loo_eval.py over loo_r034)
if (B / "loo_eval.tsv").exists():
    E = pd.read_csv(B / "loo_eval.tsv", sep="\t"); E = E[E.setting == "r034"]
    rows = []
    for org, x in E.groupby("org"):
        rows.append({"": "mitochondrial" if org == "mito" else "plastid", "genomes": x.acc.nunique(), "annotated exons": len(x),
                     "exact": int((x.cls == "exact").sum()), "within 3 bp": int(x.ok.astype(str).str.lower().eq("true").sum()),
                     "%": round(100 * x.ok.astype(str).str.lower().eq("true").mean())})
    save("exons_loo", pd.DataFrame(rows))

# ---------------------------------------------------------------- gene ends, 19 mitogenomes and 13 plastomes (ends/score.py)
ENDS = re.compile(r"(mito|pltd): (\d+) CDS, called (\d+), stop (\d+), start (\d+), both (\d+)")
if (B / "ends_r034p.txt").exists():
    rows = []
    for org, cds, called, stop, start, both in ENDS.findall((B / "ends_r034p.txt").read_text()):
        rows.append({"": "19 mitogenomes" if org == "mito" else "13 plastomes", "single-exon CDS annotated": int(cds), "called": int(called),
                     "stop within 3 bp": int(stop), "start within 3 bp": int(start), "both": int(both)})
    save("ends", pd.DataFrame(rows))

# ---------------------------------------------------------------- planted-indel recall (recall/run_rel034.sh)
REC = re.compile(r"(.+?): planted (\d+), found (\d+) \(([\d.]+)%\), right type ([\d.]+)%, other calls in planted genes (\d+)")
rec = R / "build/recall/results_rel034.txt"
if rec.exists():
    before = {}
    for f, lab in (("results_ends4.txt", "single-exon, with them (end margin 25)"), ("results_tjp60.mito.txt", "mito spliced, trans-junction penalty 60"),
                   ("results_tjp60.pltd.txt", "pltd spliced, trans-junction penalty 60")):
        for m in REC.finditer((R / "build/recall" / f).read_text()):
            if m.group(1) == lab:
                before[lab.split(",")[0]] = f"{float(m.group(4)):.1f}%"
    rows = []
    for m in REC.finditer(rec.read_text()):
        key = m.group(1).split(",")[0]
        rows.append({"": {"single-exon": "single-exon genes", "mito spliced": "mitochondrial spliced genes", "pltd spliced": "plastid spliced genes"}[key],
                     "1-bp indels planted": int(m.group(2)), "found": int(m.group(3)), "found %": f"{float(m.group(4)):.1f}%", "before 0.3.4": before.get(key, ""),
                     "other calls in the planted genes": int(m.group(6))})
    save("recall", pd.DataFrame(rows))

# ---------------------------------------------------------------- plastid genes against PGA (build/pltd_bench)
PB = R / "build/pltd_bench"
if (PB / "summary.tsv").exists():
    S2 = pd.read_csv(PB / "summary.tsv", sep="\t"); S2 = S2.rename(columns={S2.columns[0]: ""})
    S2[""] = S2[""].replace({"poa, petB/petD/rpl16 spliced": "poa, petB/petD/rpl16 spliced (unreleased)", "PGA, Amborella": "PGA, Amborella reference"})
    save("plastid", S2)
    for key, label in (("pp", "poa 0.3.4"), ("pp2", "poa, petB/petD/rpl16 spliced (unreleased)"), ("pga1", "PGA, Amborella reference"), ("pga2", "PGA, close reference")):
        r = S2[S2[""] == label].iloc[0]
        NUM.update({f"{key}_all": f"{int(r['CDS, every exon placed']):,}", f"{key}_spl": int(r["spliced (of 744)"]), f"{key}_single": f"{int(r['single-exon (of 3,725)']):,}",
                    f"{key}_ss": f"{int(r['allowing start/stop choice']):,}", f"{key}_exact": f"{int(r['exact to the base']):,}", f"{key}_nc": int(r["not called"]),
                    f"{key}_time": r["median time"]})
    M = {t: pd.read_csv(PB / f"results/{t}.models.tsv", sep="\t") for t in ("poa", "poa_final2", "pga_close", "pga_amb")}
    for d in M.values():
        d["i"] = d.groupby(["genome", "gene"]).cumcount()
    def versus(x, y):
        m = M[x].merge(M[y], on=["genome", "gene", "i"], suffixes=("_x", "_y"))
        return m, m[m.all_x & ~m.all_y], m[~m.all_x & m.all_y]
    m, xo, yo = versus("poa", "pga_close")
    three = ["petb", "petd", "rpl16"]
    rest = yo[~yo.gene.isin(three)]
    NUM.update(p_both=int((m.all_x & m.all_y).sum()), p_poa_only=int(len(xo)), p_pga_only=int(len(yo)), p_neither=int((~m.all_x & ~m.all_y).sum()),
               p_rps12_poa=int((xo.gene == "rps12").sum()), p_three_pga=int(yo.gene.isin(three).sum()), p_rest=int(len(rest)), p_rest_ss=int(rest.inner_x.sum()))
    m2, xo2, yo2 = versus("poa_final2", "pga_close")
    NUM.update(p2_poa_only=int(len(xo2)), p2_pga_only=int(len(yo2)), p2_both=int((m2.all_x & m2.all_y).sum()))
    d0, d1 = M["poa"], M["poa_final2"]
    t0, t1 = d0[d0.gene.isin(three)], d1[d1.gene.isin(three)]
    NUM.update(p_three_cds=len(t0), p_three_two=int((t0.n_exons == 2).sum()), p_three_before=int(t0["all"].sum()), p_three_after=int(t1["all"].sum()))
    ov = pd.DataFrame([
        {"": "poa 0.3.4", "placed by both": NUM["p_both"], "poa only": NUM["p_poa_only"], "PGA only": NUM["p_pga_only"], "by neither": NUM["p_neither"]},
        {"": "poa, three genes spliced", "placed by both": NUM["p2_both"], "poa only": NUM["p2_poa_only"], "PGA only": NUM["p2_pga_only"],
         "by neither": int((~m2.all_x & ~m2.all_y).sum())}])
    save("plastid_overlap", ov)

# ---------------------------------------------------------------- numbers for the prose
def g(t, kind, i):
    return S[f"{t}"][kind][i]


if "gR34_p10" in S:
    NUM.update(held_cds=g("gR34_p10", "models", 4), ship_cds=g("b034_ship_p10", "models", 4), pmga_cds=g("pmga034_p10", "models", 4),
               held_exact=g("gR34_p10", "models", 10), pmga_exact=g("pmga034_p10", "models", 10), held_ss=g("gR34_p10", "models", 9),
               pmga_ss=g("pmga034_p10", "models", 9), held_spliced=g("gR34_p10", "models", 5), pmga_spliced=g("pmga034_p10", "models", 5),
               held_single=g("gR34_p10", "models", 7), pmga_single=g("pmga034_p10", "models", 7),
               held_found=g("gR34_p5", "edits", 2), held_right=g("gR34_p5", "edits", 5), pmga_found=g("pmga034_p5", "edits", 2), pmga_right=g("pmga034_p5", "edits", 5))
with open(OUT / "numbers.typ", "w") as fh:
    fh.write("// figures the prose of benchmark_0.3.4.typ quotes; written by build/bench034/make_report_data.py\n")
    for k, v in NUM.items():
        fh.write(f"#let {k.replace('_', '-')} = [{v}]\n")
print("numbers:", NUM)
