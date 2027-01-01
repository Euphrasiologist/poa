# poa documentation

| File | What it covers |
|---|---|
| [qc.md](qc.md) | the pass/flag/fail rules of `<name>.qc.tsv`, and where they come from |
| [gene-models.md](gene-models.md) | frameshift calls, exon placement, gene starts and ends, genes across a circular contig's origin, and how well each was checked |
| [lineages.md](lineages.md) | the six reference lineages: how one is chosen, what each is built from, held-out results |
| [organelle-transfers.md](organelle-transfers.md) | `--cross-search` and `--cross-align`: the other organelle's genes, and stretches shared with it |
| [reference-data.md](reference-data.md) | the oatkDB databases, rRNA models, exon templates and editing profiles poa reads |
| [dataset.md](dataset.md) | `poa dataset`: the QC gate, graph linearisation and promotion, run on a whole dataset, and how they were checked |
| [python.md](python.md) | building the references: the Python builders in `src/poa`, their inputs, tests |
| [modules/](modules/) | the READMEs of the Python poa's modules (up to 0.4.0): each method and the reasoning behind it |

The reports in `reports/` hold the benchmarks against PMGA and PGA. `dev/rustport/README.md` records how the
Rust binary was checked against the Python poa.
