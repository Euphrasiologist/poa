"""score_pltd.py LABEL TOOL [ACC...] : plastid protein-gene models of RefSeq plastomes (test_set.tsv) against each
record's own annotation, scored as build/rnaedit/pilot/score_models.py scores mitochondrial ones (the same rules):
per annotated CDS (every copy; a location listed twice counted once) the tool's model of that gene, any copy, that fits it
best; an exon is placed when both ends are within 3 bp (abutting predicted exons also count as the one exon they make);
a CDS is placed when every exon is; "allowing start/stop choice" lets the gene's own start differ by up to 60 bp and its
stop by up to 6; "exact" is every exon end to the base, the stop codon in or out. TOOL is poa (results/poa/ACC/ACC.pltd.gff,
the final GFF, so both inverted-repeat copies count) or pga:MODE (results/pga_MODE/ACC.gb, MODE amb or close). GenBank is read with `mmft features`.
Writes results/LABEL.models.tsv; prints totals."""
import re, subprocess, sys
from pathlib import Path
import pandas as pd

B = Path(__file__).resolve().parent
label, tool, accs = sys.argv[1], sys.argv[2], sys.argv[3:] or list(pd.read_csv(B / "test_set.tsv", sep="\t").accession)
SYN = {"pafi": "ycf3", "pafii": "ycf4", "pbf1": "psbn", "lhba": "psbz", "ycf9": "psbz", "ycf10": "cema", "ycf5": "ccsa", "ycf6": "petn",
       "ycf7": "petl", "ycf8": "psbt", "ycf12": "psb30", "clpp1": "clpp", "rpl23a": "rpl23", "orf31": "petl", "ycf31": "petl"}
PLASTID = set("""accd atpa atpb atpe atpf atph atpi ccsa cema chlb chll chln clpp infa matk ndha ndhb ndhc ndhd ndhe ndhf ndhg ndhh ndhi ndhj
ndhk peta petb petd petg petl petn psaa psab psac psai psaj psba psbb psbc psbd psbe psbf psbh psbi psbj psbk psbl psbm psbn psbt psbz
psb30 rbcl rpl14 rpl16 rpl2 rpl20 rpl22 rpl23 rpl32 rpl33 rpl36 rpoa rpob rpoc1 rpoc2 rps11 rps12 rps14 rps15 rps16 rps18 rps19 rps2
rps3 rps4 rps7 rps8 ycf1 ycf2 ycf3 ycf4""".split())
norm = lambda g: SYN.get(g.lower(), g.lower())  # noqa: E731


def parts(loc):
    """A GenBank location as its parts in transcript order, each (start0, end)."""
    loc = loc.replace("<", "").replace(">", "")
    m = re.fullmatch(r"complement\((?:join|order)\((.*)\)\)", loc)
    if m:
        return [(int(a) - 1, int(b)) for a, b in re.findall(r"(\d+)\.\.(\d+)", m.group(1))][::-1]
    return [(int(a) - 1, int(b)) for a, b in re.findall(r"(\d+)\.\.(\d+)", loc)]


def features(gb):
    out = subprocess.run(["mmft", "features", "-t", "CDS", "-l", str(gb)], capture_output=True, text=True, check=True).stdout
    rows = [l.split("\t") for l in out.splitlines()[1:] if l]
    return [(norm(r[1]), r[7]) for r in rows]


def poa_models(acc):
    gff = next((B / "results" / tool / acc).glob("*.pltd.gff")); mrna, cds = {}, {}
    for line in open(gff):
        if line.startswith("##FASTA"):
            break
        f = line.rstrip("\n").split("\t")
        if len(f) != 9:
            continue
        a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        if f[2] == "mRNA":
            mrna[a["ID"]] = a.get("Name", "")
        elif f[2] == "CDS":
            cds.setdefault(a["Parent"], []).append((int(f[3]) - 1, int(f[4])))
    return [(norm(mrna[m]), ex) for m, ex in cds.items() if m in mrna]


def pga_models(acc):
    return [(g, parts(loc)) for g, loc in features(B / f"results/pga_{tool.split(':')[1]}" / f"{acc}.gb")]


rows, extra = [], []
for acc in accs:
    try:
        models = pga_models(acc) if tool.startswith("pga:") else poa_models(acc)
    except (FileNotFoundError, StopIteration, subprocess.CalledProcessError):
        print("skip", acc); continue
    seen, used = set(), set()
    for g, loc in features(B / "gb" / f"{acc}.gb"):
        if g not in PLASTID or loc in seen:
            continue
        seen.add(loc); ex = parts(loc); k = len(ex); best = None
        for i, (mg, px) in enumerate(models):
            if mg != g:
                continue
            run = []
            for q in sorted(px):
                if run and q[0] - run[-1][1] <= 1: run[-1] = (run[-1][0], q[1], run[-1][2] + 1)
                else: run.append((q[0], q[1], 1))
            pxx = px + [(a, b) for a, b, n in run if n > 1]; placed = inner = exact = 0
            for j, (a, b) in enumerate(ex):
                ta, tb = (60 if j == 0 else 3), (6 if j == k - 1 else 3)
                placed += any(abs(p[0] - a) <= 3 and abs(p[1] - b) <= 3 for p in pxx)
                inner += any(abs(p[0] - a) <= ta and abs(p[1] - b) <= tb for p in pxx) or any(abs(p[0] - a) <= tb and abs(p[1] - b) <= ta for p in pxx)
                exact += any((p[0] == a or (j in (0, k - 1) and abs(p[0] - a) == 3)) and (p[1] == b or (j in (0, k - 1) and abs(p[1] - b) == 3)) for p in pxx)
            if best is None or (inner, placed, exact) > best[:3]:
                best = (inner, placed, exact, i, len(px))
        if best is None:
            rows.append(dict(genome=acc, gene=g, n_exons=k, called=False, placed=0, all=False, inner=False, exact=False, pred_exons=0)); continue
        used.add(best[3])
        rows.append(dict(genome=acc, gene=g, n_exons=k, called=True, placed=best[1], all=best[1] == k, inner=best[0] == k, exact=best[2] == k, pred_exons=best[4]))
    extra += [(acc, m[0]) for i, m in enumerate(models) if i not in used and m[0] in PLASTID]
D = pd.DataFrame(rows); (B / "results").mkdir(exist_ok=True); D.to_csv(B / "results" / f"{label}.models.tsv", sep="\t", index=False)
s = D[D.n_exons > 1]; o = D[D.n_exons == 1]
print(f"{label}: {D.genome.nunique()} genomes, {len(D)} annotated CDS, {D.n_exons.sum()} exons | exons placed within 3 bp {D.placed.sum()} | CDS with every exon placed {int(D['all'].sum())} "
      f"(spliced {int(s['all'].sum())}/{len(s)}, single-exon {int(o['all'].sum())}/{len(o)}) | allowing start/stop choice {int(D.inner.sum())} | exact to the base {int(D.exact.sum())} | not called {int((~D.called).sum())} | "
      f"extra models {len(extra)}")
bad = D[~D["all"]]; print("  not fully placed:", bad.gene.value_counts().head(20).to_dict())
print("  not called:", D[~D.called].gene.value_counts().head(20).to_dict())
