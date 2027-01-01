# `poa dataset`: the stages run on a whole dataset

`poa run` annotates one sample. `poa dataset` holds the stages that judge each assembly
against the rest of a dataset, or that change the dataset's own files. These are the QC gate and
the reference `poa run` scores samples against, the two ways of linearising an assembly graph, and
the promotion of resolved genomes into the dataset. They are the Python poa's `qc_basic_stats`
01-05 and `qc_reference.py`, and `linearize` 01-07, ported to Rust. They write the same files, byte
for byte (see [How it was checked](#how-it-was-checked)).

## The data root

Every step runs on a data root laid out as oatk's output for many species:

```
ROOT/data/mito/<Species>/<prefix>.mito.gfa, .mito.ctg.fasta, .mito.ctg.bed, .mito.bed, .annot_mito.txt
ROOT/data/plastid/<Species>/<prefix>.pltd.gfa, ...
ROOT/meta/file.txt          species <tab> HiFi read file, one line per file (resolve-one only)
ROOT/analysis/              written by poa dataset: qc_basic_stats/{results,work}, linearize/{results,work}
```

`--root` names it; without it, `$PLANT_ORGANELLE_DATA_ROOT`, else the current directory.
A species directory with several oatk runs uses the one the Python's `species_discovery` picks,
with the same warning.

## Steps

| `poa dataset` | Writes (under `ROOT/analysis/`) | Python original | Runs |
|---|---|---|---|
| `qc` | all five below, in order | `qc_basic_stats` 01-05 | minimap2 |
| `gfa-stats` | `qc_basic_stats/results/gfa_stats.tsv`: per subgraph, gfatk stats | 01 | |
| `contig-stats` | `contig_stats.tsv`: per contig, length, nv, circular, GC% | 02 | |
| `gene-matrix` | `gene_matrix_{mito,pltd}.tsv`: genes from oatk's ctg.bed | 03 | |
| `core-genes` | `core_genes_{mito,pltd}.tsv`: each gene's prevalence | 04 | |
| `qc-summary` | `qc_summary.tsv`: pass / flag / fail per species and organelle | 05 | minimap2 |
| `qc-reference` | `core_genes.tsv`, `size_reference.tsv` for `poa run`'s QC | `qc_reference.py` | |
| `linear` | `linearize/results/linear/`, `linear_summary.tsv`: gfatk linear per graph | `linearize` 01 | |
| `resolve-targets` | `linearize/work/resolve_targets.tsv` | 02 | |
| `resolve` | one LSF job per target (`bsub`), each running `resolve-one` | 03 | bsub |
| `resolve-one` | `linearize/results/resolve/ORG/SPECIES.resolve.fasta` | `_resolve_one.sh` | minimap2, GraphAligner |
| `resolve-summary` | `linearize/results/resolve_summary.tsv` | 04 | |
| `restore` | puts back oatk Pathfinder's contigs; a plan unless `--apply` | 07 | pathfinder |
| `promote` | replaces missing or unjoined contigs with resolved circuits | 05 | pathfinder |
| `reannotate` | ctg.bed for promoted contigs, from oatk's archived hits | 06 | |

`restore`, `promote` and `reannotate` change `ROOT/data/`. They move the files they replace into
the species' `superseded/` and delete nothing. Each logs what it did to
`ROOT/meta/promotion_log_<timestamp>.tsv`. The Python modules' READMEs ([modules/](modules/),
especially [linearize](modules/linearize.md)) explain each step's rules and where they came from.

## A dataset from start to end

```bash
export PLANT_ORGANELLE_DATA_ROOT=/path/to/root
poa dataset qc -t 16                              # the QC gate: analysis/qc_basic_stats/results/
poa dataset linear -t 16                          # tier 1: gfatk linear on every graph
poa dataset resolve-targets                       # tier 2: the species with no resolved contig
poa dataset resolve -t 16 --queue long            # one LSF job per target (or run resolve-one yourself)
poa dataset resolve-summary
poa dataset restore --apply                       # oatk's own genome first, where Pathfinder can rebuild it
poa dataset promote                               # then circuits that place enough of the graph
poa dataset reannotate --promotion-log meta/promotion_log_<timestamp>.tsv
poa dataset qc -t 16                              # the gate again, on the promoted contigs
```

The table-writing steps are incremental, as the Python's were. A species is recomputed when its
input is newer than the table, or with `--force`. `--species-list FILE` limits a step to the
species named. `poa dataset qc-reference --out DIR` writes the reference that `poa run` builds
into the binary (`data/pipeline/qc_basic_stats/reference/`; rebuild after replacing it).

## Programs it runs

The steps use gfatk 0.9.0 (stats, linear, fasta, resolve) as a library. They also replace three
tools with their own code: `seqkit fx2tab -g`, `gfatools gfa2fa` and `samtools fasta -F 0x904`.
Four programs stay external, run only by the steps in the table, and `poa check` lists them:

- minimap2, for qc-summary's cross-organelle check and for recruiting reads in resolve-one;
- GraphAligner, for aligning the recruited reads to the graph;
- oatk's pathfinder, which restore and promote use to rebuild oatk's own contigs;
- `bsub`, for `resolve` only.

Each is looked for on `PATH`, then at the path the Python poa used; `poa check` shows which it
found.

## Differences from the Python scripts

- Some summaries on stderr differ in layout: `promote` prints a table where the Python printed a
  pandas Series. The files written are the same.
- `resolve` submits its jobs itself (as `03_recruit_and_resolve.sh` did), with the same job names
  and the same check for jobs already running.
- One bug is kept, so the tables match. With gfatk 0.9.0, `linearize` 01 reads every walk as
  subgraph 1 with an unknown circularity. gfatk 0.9.0 added `subgraph-N:is_circular-B` to its
  walk headers, and the Python's header pattern takes that into the node name. So in
  `linear_summary.tsv`, walks of later subgraphs are filed under subgraph 1, and `is_circular` is
  empty for walks.

## Speed

The steps that only read the dataset, on the whole plant organellar dataset, in one job on one
node with the inputs already in the page cache (`bench_dataset.sh`):

| Step | Python | poa, 1 thread | poa, 4 threads | Peak memory (Python / poa, 1 thread) |
|---|---|---|---|---|
| gfa-stats | 259 s | 11.5 s | 5.1 s | 71 / 15 MB |
| contig-stats | 279 s | 17.8 s | 6.8 s | 76 / 17 MB |
| gene-matrix | 123 s | 15.1 s | 4.6 s | 220 / 175 MB |
| core-genes | 2.4 s | 0.5 s | 0.4 s | 105 / 96 MB |
| qc-summary | 105 s | 86 s | 28 s | 111 / 95 MB |
| linear | 75 s | 13.2 s | 9.6 s | 82 / 74 MB |
| all six | 843 s | 144 s | 54 s | |

qc-summary's time goes mostly to minimap2, which both run for the cross-organelle check. The
Python ran gfatk once per graph and seqkit once per contig FASTA. poa runs gfatk as a library,
and uses its own code in place of seqkit. poa's memory for linear comes from a later run on 4 threads, after
linear was changed to write each FASTA as soon as it is made; before that it held every sequence
until the end (704 MB). The times are from before that change.

## How it was checked

`dev/rustport/dataset/` holds the scripts. All runs used the plant organellar dataset (1,458
species, 2,880 graphs), with the same minimap2 2.31, GraphAligner 1.0.19 and oatk pathfinder
on both sides.

The steps that only read the dataset were run by the Python scripts (`py_golden.sh`) and by the
binary (`rs_golden.sh`) on the whole dataset. Both also ran a `--species-list --force` rerun of
gfa-stats, contig-stats, gene-matrix and linear on 10 species, which merges new rows into the
existing tables. `compare_dataset.py` compared 2,900 files: every table, the 2,880 linear FASTA
files, and qc-reference's output. 2,896 are byte-identical. The other four are the core-gene tables,
before and after the rerun, and they differ only in the order of genes with equal prevalence.
pandas sorts them with numpy's quicksort, and numpy 2.x sorts with x86-simd-sort on CPUs with AVX2
or AVX-512, so the Python's order depends on the CPU. poa ports numpy's scalar quicksort. Its
tables are byte-identical to the Python's run with numpy's SIMD dispatch turned off
(`NPY_DISABLE_CPU_FEATURES="X86_V3 X86_V4"`), and the same on every CPU. Nothing reads that order
(qc-summary treats the core genes as a set; qc-reference sorts them).

restore, promote and reannotate were run by `mut_golden.sh` on a data root of copied species
directories. It has 44 entries (`mut_species.tsv`), chosen and set up to reach every branch:

- promoted mitochondria as they are, and set back to their state before promotion;
- plastids that restore had rebuilt, as they are, with the genome removed, and with it emptied;
- unjoined and resolved contigs with and without circuits;
- a resolve result with no graph to pair with;
- species that were never targets.

Each side ran seven steps on its own copy: restore (a plan), promote --dry-run, promote,
reannotate on promote's log, restore --apply, restore, and promote again. Afterwards the two trees
were identical, file for file, and so were every step's stdout and promotion log.

resolve-one was run against `_resolve_one.sh` by `resolve_golden.sh`, on read subsets. These were
the first 60,000 reads of one *Carlina vulgaris* read file (plastid) and 200,000 of *Mertensia
maritima* (mito). The segment FASTA, the recruited reads (1,934 and 21,858), the extract log and
the resolved circuits were identical. The circuits also matched the gfatk 0.9.0 binary's on poa's
own GAF. GraphAligner's GAF for *Mertensia* differed in 29 of 983,704 alignments: equal-scoring
placements on repeat copies, which its four threads broke differently in the two runs.

Not covered: the incremental path triggered by a newer input file (the reruns above used
`--force`), the `resolve` submitter (`bsub`), and the Python's `--timeout` for linear. In the
Python that limit stops the whole step with an error when one graph takes over 120 s; the binary
has no limit.
