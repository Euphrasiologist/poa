#!/usr/bin/env python3
"""mut_farm.py DATASET FARM SPECIES_TSV : build the data root mut_golden.sh runs promote / reannotate / restore on.

FARM/data/{mito,plastid}/SPECIES/ are real copies (these steps move and rewrite files, and would write through
symlinks into the dataset), set up as SPECIES_TSV says (see mut_species.tsv); FARM/analysis/linearize/results/
resolve/ORG/ and FARM/analysis/linearize/work/ hold copies of each target's resolve FASTA, .version and resolve.log;
FARM/meta/ starts empty. Nothing in DATASET is written. Deterministic: the same inputs give the same tree.
"""
import shutil
import sys
from pathlib import Path

DATA_DIR = {"mito": "mito", "pltd": "plastid"}
ARCHIVED = ("ctg.fasta", "ctg.bed", "bed", "annot")


def name(prefix: str, org: str, key: str) -> str:
    return f"{prefix}.annot_{org}.txt" if key == "annot" else f"{prefix}.{org}.{key}"


def main() -> None:
    dataset, farm, table = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    (farm / "meta").mkdir(parents=True)
    work = farm / "analysis/linearize/work"
    work.mkdir(parents=True)
    for line in table.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        org, species, how = line.split("\t")
        src_resolve = dataset / "analysis/linearize/results/resolve" / org
        dst_resolve = farm / "analysis/linearize/results/resolve" / org
        dst_resolve.mkdir(parents=True, exist_ok=True)
        if how.startswith("nogfa:"):
            donor = how.split(":", 1)[1]
            shutil.copyfile(src_resolve / f"{donor}.resolve.fasta", dst_resolve / f"{species}.resolve.fasta")
            continue
        for suffix in (".resolve.fasta", ".resolve.version"):
            f = src_resolve / f"{species}{suffix}"
            if f.exists():
                shutil.copyfile(f, dst_resolve / f.name)
        log = dataset / "analysis/linearize/work" / f"{species}.{org}.resolve.log"
        if log.exists():
            shutil.copyfile(log, work / log.name)
        d = farm / "data" / DATA_DIR[org] / species
        shutil.copytree(dataset / "data" / DATA_DIR[org] / species, d, symlinks=True)
        if how == "asis":
            continue
        gfa = sorted(d.glob(f"*.{org}.gfa"))[0]
        prefix = gfa.name[: -len(f".{org}.gfa")]
        cur = d / name(prefix, org, "ctg.fasta")
        if how == "missing":
            cur.unlink()
        elif how == "empty":
            cur.write_text("")
        elif how == "unpromote":
            sup = d / "superseded"
            assert "resolver=gfatk_resolve" in open(cur).readline(), (org, species)
            for key in ARCHIVED:
                old = sup / name(prefix, org, key)
                if old.exists():
                    (d / old.name).unlink(missing_ok=True)  # the circuit, and 06's ctg.bed and annot copy
                    shutil.move(old, d / old.name)
            if not any(sup.iterdir()):
                sup.rmdir()
        else:
            sys.exit(f"{table}: unknown set-up {how!r} for {org} {species}")


if __name__ == "__main__":
    main()
