# Building the references

poa is the Rust binary. The Python in `src/poa` builds the reference profiles and tables that
the binary embeds: everything under `data/pipeline/` (see [reference-data.md](reference-data.md)).
You only need it to rebuild or extend those references, for example for a new lineage. The
builders read and write `data/pipeline/` of the checkout they run from, so the package is
installed editable.

The Python pipeline that poa was ported from (`poa run`, the dataset stages and their tests)
is in the repository's history up to tag 0.4.0. Its module READMEs, with the reasoning behind
each method, are in [modules/](modules/).

## Install

```bash
git clone https://github.com/Euphrasiologist/poa.git
cd poa
conda env create -f environment.yml      # python, pandas, biopython, mafft, orfedit
conda activate poa-references
pip install -e .
```

`00a_fetch_references.py` and `00b_build_lineage_profiles.py --fetch` download GenBank records
from NCBI.

## The builders

| Script (under `src/poa/pipeline/`) | Writes (under `data/pipeline/`) | From |
|---|---|---|
| `trans_splicing/src/00a_fetch_references.py [--lineage L] [--organelle O]` | `trans_splicing/reference/genbank/`, `raw/` (or the lineage's or the plastid's) | NCBI RefSeq genomes listed in `reference_genes.py` |
| `trans_splicing/src/00_build_exon_profiles.py [--lineage L] [--organelle O]` | the exon and whole-gene templates `transsplice` runs with (`profiles/`) | `raw/`, `raw_rna/` and `junctions.tsv` |
| `editing/src/00b_build_lineage_profiles.py --lineage L [--organelle O]` | a lineage's orfedit profiles (`editing/reference/lineages/L/`, `profiles_refseq/`) | the cached GenBank records and RNA-edited genes |
| `editing/src/00_build_reference_profiles.py` | orfedit profiles from a dataset's own gene calls | a data root's `annotation/results/genes/` |
| `trans_splicing/src/02_bootstrap_refine.py` | refined angiosperm `whole_gene.pssm` | a dataset's reconstructed genes (below) |
| `python -m poa.pipeline.editing.frameshift_reference EDITING [RECONSTRUCTED]` | `editing/reference/frameshifts_dtol.tsv` | a dataset's frameshifts (below) |
| `python -m poa.pipeline.trans_splicing.column_mask GENES --lineage L` | a lineage's whole-gene column mask | reconstructed genes |

Each script's `--help` has the details, and the module docstrings explain the choices. The
lineages and their genomes are listed in `trans_splicing/reference_genes.py`, and the lineage
directories under `data/pipeline/` have READMEs giving their sources.

After changing anything under `data/pipeline/`, rebuild the binary (`cargo build --release` in
`rust/`). `build.rs` packs the files again, and their hash names a new cache directory, so the
old unpacked copy is not reused. To try references without rebuilding, point
`POA_PIPELINE_DIR` at a `data/pipeline` directory.

## Inputs from poa run

Three builders learn from a whole dataset. They read tables that `poa run` writes per sample,
joined into one file with a single header (each table has a `species` column):

```bash
# the editing and reconstruction frameshifts of every sample, with the default lineage's profiles
awk 'FNR > 1 || NR == 1' runs/*/tables/frameshifts.tsv > frameshifts.tsv
awk 'FNR > 1 || NR == 1' runs/*/tables/reconstructed_frameshifts.tsv > reconstructed_frameshifts.tsv
python -m poa.pipeline.editing.frameshift_reference frameshifts.tsv reconstructed_frameshifts.tsv

# 02_bootstrap_refine.py reads ROOT/analysis/trans_splicing/results/reconstructed_genes.tsv and
# the lineage of each species from ROOT/analysis/editing/results/lineage.tsv
mkdir -p ROOT/analysis/trans_splicing/{results,work} ROOT/analysis/editing/results
awk 'FNR > 1 || NR == 1' runs/*/tables/reconstructed_genes.tsv > ROOT/analysis/trans_splicing/results/reconstructed_genes.tsv
awk 'FNR > 1 || NR == 1' runs/*/tables/lineage.tsv > ROOT/analysis/editing/results/lineage.tsv
PLANT_ORGANELLE_DATA_ROOT=ROOT python src/poa/pipeline/trans_splicing/src/02_bootstrap_refine.py
```

## Tests

```bash
python -m unittest discover -s tests -p "test_*.py"
```

These tests cover the profile maths, the lineage tables and the bundled references. GitHub
Actions runs them on Python 3.10 and 3.12 on every push (`.github/workflows/tests.yml`). The
binary has its own tests in `rust/`. The comparison of the binary with the Python pipeline
(`dev/rustport/`) runs on a frozen copy of the Python.
