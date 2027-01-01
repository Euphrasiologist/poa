# poa - plant organelle annotator

poa is a command-line tool that annotates plant mitochondrial and plastid genome assemblies. It
reads the contigs (FASTA) and, optionally, the assembly graph (GFA). It writes GFF3 and TSV
tables: gene calls, RNA-editing-aware gene models, spliced and trans-spliced genes, frameshifts
and a pass/flag/fail QC line. It is one binary with its references built in.

It grew out of a need to annotate over 300 mitogenomes for a
[paper](https://www.biorxiv.org/content/10.64898/2026.10.26.761860v1.abstract).

## Install

```sh
# a binary for Linux x86-64; for macOS, poa-aarch64-apple-darwin or poa-x86_64-apple-darwin
curl -L https://github.com/Euphrasiologist/poa/releases/latest/download/poa-x86_64-unknown-linux-gnu.tar.xz | tar xJ
mv poa-x86_64-unknown-linux-gnu/poa ~/.local/bin/    # or anywhere on your PATH
# or from source, with Rust 1.91 or later
cargo install --locked --git https://github.com/Euphrasiologist/poa poa
poa check                                          # ends "all good"
```

The Linux binary needs glibc 2.34 or later (Ubuntu 22.04, RHEL 9); elsewhere, build from source.
minimap2 on the PATH is optional: the QC table's cross-organelle check runs it. Bioconda's `poa`
is a different tool, the POA v2 aligner. The Python in `src/poa` only builds the references the
binary embeds ([docs/python.md](docs/python.md)); the Python pipeline poa was ported from is at
tag 0.4.0.

## Usage

```sh
# both organelles, with their assembly graphs, on 8 threads
poa run --mito sample.mito.ctg.fasta --mito-gfa sample.mito.gfa \
        --pltd sample.pltd.ctg.fasta --pltd-gfa sample.pltd.gfa -o out/ -t 8
# one organelle, contigs only (.gz is fine)
poa run --pltd sample.pltd.fasta.gz -o pltd_out/
# a fern: force its reference lineage
poa run --mito Asplenium.mito.fasta --lineage fern -o fern_out/
# also look for DNA one organelle has taken from the other
poa run --mito m.fasta --pltd p.fasta --cross-search --cross-align -o out/
```

From a clone of the repository, the bundled *Arabidopsis thaliana* assemblies make a test run:

```sh
M=tests/data/mito/Arabidopsis_thaliana/Arabidopsis_thaliana.mito
P=tests/data/plastid/Arabidopsis_thaliana/Arabidopsis_thaliana.k1001.s31.c100.pltd
poa run --mito $M.ctg.fasta.gz --mito-gfa $M.gfa.gz --pltd $P.ctg.fasta.gz --pltd-gfa $P.gfa.gz \
        -n Arabidopsis_thaliana -o test_out -t 4
```

| Command | What it does |
|---|---|
| `poa run` | annotates one sample's mitochondrial and/or plastid assembly |
| `poa check` | reports the external programs it can use and unpacks the built-in references into the cache |
| `poa dataset` | the stages run on a whole dataset: the QC gate, graph linearisation, promotion of resolved genomes ([docs/dataset.md](docs/dataset.md)) |

| Option of `poa run` | What it is for |
|---|---|
| `--mito`, `--pltd` | contig FASTA of each organelle, from oatk or any other assembler; one or both |
| `--mito-gfa`, `--pltd-gfa` | the assembly graph, for unitig coordinates and the graph QC checks |
| `-o`, `-n` | output directory; sample name in file names (default: the first input's name up to its first `.`) |
| `--lineage` | `auto` (default), or force `angiosperm`, `moss`, `liverwort`, `fern`, `horsetail` or `lycophyte` ([docs/lineages.md](docs/lineages.md)) |
| `--genus` | genus for the QC genome-size check (default: the first word of the name) |
| `--cross-search`, `--cross-align` | the other organelle's genes, and stretches shared with it ([docs/organelle-transfers.md](docs/organelle-transfers.md)) |
| `--trnascan-full` | tRNAscan-SE without its `--mid` filter: minutes rather than seconds, for tRNA hits of 25 bits or less |
| `-t`, `--force` | threads (default 4); replace an existing `OUTDIR/work` |

A graph alone is not enough: poa annotates contigs and does not choose a path through the graph.

## Output

| File in OUTDIR | What it holds |
|---|---|
| `<name>.<mito\|pltd>.gff` | contig-level GFF3 |
| `<name>.<mito\|pltd>.unitig.gff` | unitig-level GFF3 (with a GFA) |
| `<name>.qc.tsv` | `pass`/`flag`/`fail` per organelle, with the reasons and the measurements ([docs/qc.md](docs/qc.md)) |
| `tables/` | the TSV tables below |
| `logs/<stage>.log` | each stage's messages; `work/` holds intermediate files |

| Table | One row per |
|---|---|
| `gene_calls.tsv` | gene call (nhmmscan on oatkDB's models, tRNAscan-SE, rRNA): contig, start, end, strand, score |
| `edited_gene_calls.tsv` | single-exon protein-coding gene after editing-aware correction: corrected ends, edits, protein |
| `predicted_edits.tsv`, `reconstructed_edits.tsv` | predicted RNA edit (`C>U`, or `U>C` in ferns and clubmosses) |
| `reconstructed_genes.tsv`, `_exons.tsv`, `_junctions.tsv` | spliced gene; each placed exon; each exon junction (cis or trans) |
| `frameshifts.tsv`, `reconstructed_frameshifts.tsv` | change of reading frame inside a gene: an assembly indel or a pseudogene |
| `lineage.tsv` | the reference lineage chosen, and the margins it was chosen by |
| `linearization_qc.tsv`, `low_depth_paths.tsv` | how much of the graph the contigs hold; low-depth side paths (with a GFA) |
| `organelle_transfers.tsv` | the other organelle's DNA (with `--cross-search` or `--cross-align`) |

GFF3 coordinates are 1-based and inclusive. A gene has gene, mRNA and CDS (or tRNA, rRNA)
features. Its attributes say how it was found (`tool_support`, `annotation_tier`,
`model_coverage`), where it lies on the graph (`unitig_loc=u66:1199-1295:+`) and how many
internal stops it has (`n_internal_stops`). Each RNA edit is a `sequence_alteration` feature
(`edited_from=C;edited_to=T`), and each frame change a `frameshift` feature. `poa run` ends with a QC line and a frameshift line per organelle:

```
[poa] QC mito: pass -> Arabidopsis_thaliana.qc.tsv
[poa] frameshifts mito: 2, 0 not seen in DToL - rps14 (in 12 DToL), rps19 (in 4 DToL) -> tables/frameshifts.tsv
```

How the gene models are built and checked, including genes across a circular contig's origin:
[docs/gene-models.md](docs/gene-models.md).

## Performance

- On 22 angiosperm mitogenomes, each with its genus held out of the references, poa 0.3.4
  placed every exon in 276 of 333 annotated coding sequences, PMGA in 269, and ran 13 times
  faster on one core ([report](reports/benchmark_0.3.4.pdf)).
- On 53 RefSeq plastomes outside its references, poa 0.3.5 placed every exon in 3,803 of 4,469
  coding sequences, PGA in 3,848 (same report).
- Six reference lineages (angiosperm, moss, liverwort, fern, horsetail, clubmoss), chosen per
  sample from its mitochondrial genes: right for all 153 Darwin Tree of Life assemblies tested.

Speed on one thread, against the Python poa 0.3.5:

| Run (data) | poa 0.4.0 | Python poa 0.3.5 | Peak memory (0.4.0 / Python) |
|---|---|---|---|
| *Arabidopsis thaliana* test data: mito 369 kb, plastid 154 kb, both graphs | 69 s | 213 s | 1,468 / 1,097 MB |
| *Vitis vinifera* mitogenome (RefSeq, 773 kb) | 46 s | 198 s | 634 / 369 MB |
| RefSeq plastome NC_043774.1 (178 kb) | 24 s | 135 s | 1,081 / 797 MB |
| *Anastrophyllum donnianum* (liverwort): mito 147 kb, plastid 119 kb, both graphs | 356 s | 544 s | 1,023 / 703 MB |
| *Asplenium ceterach* (fern): mito 279 kb in 3 contigs, plastid 150 kb, both graphs | 56 s | 160 s | 696 / 416 MB |

Both ran in one LSF job on one node, taking turns to go first (`dev/rustport/bench_speed.sh`).
Peak memory is that of the largest process (GNU time). The binary holds the HMM profiles in
memory for its scans; the Python poa runs HMMER as separate processes. The binary's output is the Python poa's, byte for byte, on
191 runs (Arabidopsis, 19 RefSeq mitogenomes, 53 RefSeq plastomes, 108 Darwin Tree of Life
assemblies, 10 cross-organelle runs), apart from the order of orfedit's blocks in three tables
on 29 of them. The accuracy figures above therefore hold for 0.4.0.

## Limitations

- Annotates contigs; it does not resolve the assembly graph into a genome.
- The lineage is read from the mitochondrial genes: a plastid run alone stays on the angiosperm
  references unless `--lineage` names one.
- Quillworts and hornworts are not detected (force `fern`); *Selaginella* has no lineage of its own.
- A frameshift call cannot tell an assembly indel from a pseudogene: check it against the reads.
- Genes whose exon count differs from their template, and gene ends the references disagree on
  (ccmFc, rpl2), are the commonest errors left.
- With a GFA, a gene across a circular contig's origin stays split in two, with a warning.
- No Windows binary.

## More

- The references are built into the binary and unpacked into `~/.cache/poa` on the first run;
  `POA_CACHE` moves that. `OATKDB_MITO_FAM` and `OATKDB_PLTD_FAM` point at other oatkDB
  databases. What they are and how they were built: [docs/reference-data.md](docs/reference-data.md).
- A gene found at both ends of a circular contig is annotated on a copy whose origin is moved
  into a gene-free stretch, then mapped back as one feature running past the contig's end
  (GFF3's convention for circular sequences).
- Tests: `cargo test` in `rust/`. `dev/rustport/` holds the harness that compares the binary
  with the Python poa on 191 runs.
- [docs/README.md](docs/README.md) lists the rest of the documentation.

## Citation and related tools

Cite poa as `CITATION.cff` gives (GitHub's "Cite this repository" button reads it). poa builds on:

- [OatkDB](https://github.com/c-zhou/OatkDB): the gene-family HMMs genes are called with.
- [mmhm](https://github.com/ARU-life-sciences/mmhm): HMMER 3.4 and Infernal 1.1.5 in Rust, and
  tRNAscan-SE 2.0 on them (mmhm-trnascan).
- [orfedit](https://github.com/ARU-life-sciences/orfedit) and [transsplice](https://github.com/ARU-life-sciences/transsplice):
  editing-aware gene correction, and spliced-gene reconstruction.
- [gfatk](https://github.com/tolkit/gfatk) for graph statistics,
  [mmat](https://github.com/ARU-life-sciences/mmat) for dc-megablast, and
  [barrnap](https://github.com/tseemann/barrnap)'s rRNA models.
- `reports/benchmark_0.3.4.pdf` compares poa with PMGA (Li et al. 2025, *Plant Communications*)
  and PGA.

## Licence

poa's code is MIT. The binary contains GPL-3.0 parts (barrnap's rRNA models, mmhm-trnascan):
`rust/NOTICE` lists them.
