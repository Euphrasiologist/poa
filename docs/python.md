# The Python poa

The Python package in this repository is the pipeline poa began as. Its
`poa run` writes the same files as the Rust binary (byte for byte on the
191 test runs of `dev/rustport/`), and it holds what the binary does not:
the dataset-scale stages (`qc_basic_stats` 01-05, `linearize`) and the
scripts that build the references. It runs HMMER, tRNAscan-SE, orfedit,
transsplice, gfatk and BLAST+ as programs, where the binary has them
built in.

## Install

Every tool it runs is on conda-forge and bioconda (gfatk 0.9.0, orfedit
0.2.2 and transsplice 0.3.5 among them), so one environment holds them:

```bash
git clone https://github.com/Euphrasiologist/poa.git
cd poa
conda env create -f environment.yml      # or mamba
conda activate poa
pip install .
poa check          # ends "all good"
```

To try it on the bundled test data (about a minute):

```bash
M=tests/data/mito/Arabidopsis_thaliana/Arabidopsis_thaliana.mito
P=tests/data/plastid/Arabidopsis_thaliana/Arabidopsis_thaliana.k1001.s31.c100.pltd
poa run --mito $M.ctg.fasta.gz --mito-gfa $M.gfa.gz \
        --pltd $P.ctg.fasta.gz --pltd-gfa $P.gfa.gz \
        -n Arabidopsis_thaliana -o test_out -t 4
```

If conda cannot find one of gfatk, orfedit and transsplice at those
versions, leave them out of the environment and build them from crates.io
into it (Rust 1.85 or newer, from rustup: conda-forge's is too old to
install alongside the rest):

```bash
grep -vE '^\s*- (gfatk|orfedit|transsplice)=' environment.yml > environment.no-rust-tools.yml
conda env create -f environment.no-rust-tools.yml
conda activate poa
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y
source "$HOME/.cargo/env"
./install.sh       # into the active environment's bin/ (else ~/.cargo/bin)
pip install .
```

That route takes 3-4 minutes and about 3 GB of disk, most of it conda's
package cache, and was tested from a fresh clone on Linux x86-64 through
`poa check` and a run. The one-environment route above was checked as far
as conda's solve, on Linux x86-64.

## Stage by stage, on a whole dataset

The stages are scripts in the installed package
(`python3 -c 'import poa; print(poa.PIPELINE_DIR)'`) that run against a
**data root**: a directory containing `data/mito/<species>/` and
`data/plastid/<species>/` with each species' `*.ctg.fasta` (and,
optionally, `.gfa`). Results and work files go under the data root's
`analysis/`. Point at it with `PLANT_ORGANELLE_DATA_ROOT`, or run from
inside it. In order (`tests/smoke/run_smoke.sh` has the exact commands):

```
qc_basic_stats 01-05 -> denovo_annotation 00-04 -> editing 01 ->
trans_splicing 01 -> unitig_coords 00-01 -> qc_basic_stats 06 -> gff_export 01
```

`denovo_annotation 05` (`05_organelle_transfers.py`, what `poa run
--cross-search` and `--cross-align` run) is optional, after
`denovo_annotation 00` and before `gff_export 01`.

The dataset QC gate (`qc_basic_stats` 01-05) and `linearize` (gfatk
linear; read recruitment with minimap2 and samtools, GraphAligner and
gfatk resolve) are only in the Python package; see their READMEs under
`src/poa/pipeline/`.

## Tests

```bash
python3 -m unittest discover tests            # unit tests
tests/smoke/run_smoke.sh [DATA_ROOT] [THREADS] # end to end, installed poa
```

GitHub Actions runs the unit tests on Python 3.10 and 3.12 on every push
(`.github/workflows/tests.yml`); they need only poa's Python dependencies,
and the few that call an external tool skip themselves without it.

The smoke test builds a fresh data root from `tests/data/` (Arabidopsis
thaliana mito and plastid oatk assemblies, DToL ddAraThal4), runs the
pipeline above on it, and checks the mito GFF against RefSeq NC_037304.1
with `tests/smoke/check_arabidopsis.py`: gene content, exon structure and
editing-aware protein identity, with thresholds set just below the
dataset repo's own results so regressions fail. It then runs `poa run` on
the same inputs and requires identical GFFs. About 12 minutes on 8 cores.

## Modules

Each has its own README under `src/poa/pipeline/<module>/`:

| module | what it does |
|---|---|
| `qc_basic_stats` | per-assembly `pass`/`flag`/`fail` - the annotation stages filter against this by default |
| `denovo_annotation` | core gene calling (nhmmscan + tRNAscan-SE + barrnap) |
| `editing` | RNA-editing-aware ORF finding/correction (`orfedit`) |
| `trans_splicing` | reconstructs spliced genes (trans: `nad1`/`nad2`/`nad5`/`rps3`; cis: `nad4`/`nad7`/`ccmFc`/`cox2`/`rpl2`/`rps10`) from their exons (`transsplice`) |
| `linearize` | `gfatk`-based assembly-graph resolution to a linear sequence |
| `unitig_coords` | maps every GFA unitig onto the linearised contigs, so annotations can be given in unitig coordinates |
| `gff_export` | merges the above into one standardised GFF3 per species, contig- and unitig-level |

Every module works on a whole data root by default and takes a
`--species-list` for a subset. The LSF/`bsub` examples in these READMEs
are one cluster's convention for running at scale, not a requirement.
