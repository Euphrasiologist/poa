"""list_refseq.py : every RefSeq complete angiosperm (Magnoliopsida, txid3398) chloroplast genome in NCBI nuccore,
as accession, taxid, organism, length, into refseq_plastomes.tsv (E-utilities esearch + esummary)."""
import json, time, urllib.parse, urllib.request
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(path, **p):
    p.update(tool="plastid-bench"); time.sleep(0.4)
    with urllib.request.urlopen(E + path + "?" + urllib.parse.urlencode(p), timeout=120) as r: return r.read()
term = 'txid3398[Organism:exp] AND refseq[filter] AND chloroplast[filter] AND "complete genome"[title]'
s = json.loads(get("esearch.fcgi", db="nuccore", term=term, usehistory="y", retmode="json", retmax=0))["esearchresult"]
n, web, key = int(s["count"]), s["webenv"], s["querykey"]; print(n, "records")
rows = []
for start in range(0, n, 400):
    d = json.loads(get("esummary.fcgi", db="nuccore", query_key=key, WebEnv=web, retstart=start, retmax=400, retmode="json"))["result"]
    for uid in d["uids"]:
        r = d[uid]; rows.append((r["accessionversion"], str(r["taxid"]), r["organism"], str(r["slen"]), r["title"].replace("\t", " ")))
with open("refseq_plastomes.tsv", "w") as fh:
    fh.write("accession\ttaxid\torganism\tlength\ttitle\n")
    for r in rows: fh.write("\t".join(r) + "\n")
print(len(rows), "written")
