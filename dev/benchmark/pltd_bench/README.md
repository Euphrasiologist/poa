# Plastid head-to-head: poa 0.3.4 against PGA (2026-11-29)

poa has no plastid comparison in `reports/benchmark_0.3.4`, since PMGA does only angiosperm mitochondria. Of the three
plastid annotators asked about, PGA is the one that runs locally:
- GeSeq is a web server only.
- CPGAVAS2's own site has lapsed (herbalgenomics.org redirects elsewhere). Its web server still answers at
  47.96.249.172:16019, and the only containers are two unofficial Docker Hub images (brunomsilva/cpgavas2,
  regisaless/cpgavas2c_alpine), not pulled.

## Test set
- `list_refseq.py`: all 11,868 RefSeq complete angiosperm plastomes (NCBI E-utilities) -> `refseq_plastomes.tsv`.
- `taxonkit` gives each its order, family and genus (`taxa.tsv`).
- `exclude_genera.txt` (788 genera) holds every genus in poa's references (the plastid and mito RefSeq GenBank
  records, the lineage READMEs' RNA species) and in the DToL dataset. So poa as shipped is in effect held out by genus.
- `choose.py` (seed 34): one plastome per order from the remaining genera, 120-180 kb, binomials, no Amborellales
  -> `test_set.tsv`, 53 genomes. GenBank in `gb/`, FASTA (`mmft seq -a`) in `fa/`.
- `annotator.tsv`: 47 records name no annotation tool, 6 name Geneious. Records annotated with PGA- or GeSeq-like
  conventions would favour PGA; this can't be told from the records.

## Runs (one core each, `bq -a 1-53`)
- `run_poa.sh`: `poa run --pltd FA --lineage auto -t 1`, release tools (`build/rnaedit/rel034/bin`) -> `results/poa/ACC/`.
- `run_pga.sh MODE`: PGA (github quxiaojian/PGA 0683a0e), default options, BLAST+ 2.16.0 -> `results/pga_MODE/ACC.gb`.
  - `amb`: PGA's bundled Amborella trichopoda, as its paper annotated angiosperms.
  - `close`: a same-family (44), else same-order (7) RefSeq plastome of another genus (`choose_refs.py`, `refs.tsv`,
    `refgb/`); the 2 genomes with neither use Amborella.
- **PGA bug.** PGA names its temp files from a character set that includes `$`, and passes them to BLAST through
  the shell. About 1 run in 5 then fails silently, with an empty annotation (8 and 12 of 53 on the first pass).
  `PGA/PGA.nodollar.pl` drops `$` from that set (a one-line change, `diff PGA/PGA.pl PGA/PGA.nodollar.pl`); every
  PGA figure is from it.

## Scoring
`score_pltd.py LABEL poa|pga:amb|pga:close` applies `build/rnaedit/pilot/score_models.py`'s rules to plastid protein
genes, every annotated copy:
- an exon is placed when both ends are within 3 bp;
- start/stop choice allows 60 bp at the start and 6 at the stop;
- exact is to the base.

It reads each tool's final output (poa's GFF, so both IR copies count) and the GenBank records via `mmft features`.
Output: `results/LABEL.models.tsv`.

## Result (53 plastomes, 4,469 annotated CDS)

| | poa 0.3.4 | PGA, Amborella | PGA, close reference |
|---|---|---|---|
| CDS, every exon placed | 3,705 | 3,843 | 3,848 |
| spliced (of 744) | 473 | 455 | 461 |
| single-exon (of 3,725) | 3,232 | 3,388 | 3,387 |
| allowing start/stop choice | 4,084 | 4,188 | 4,105 |
| exact to the base | 3,526 | 3,709 | 3,739 |
| not called | 0 | 10 | 78 |
| time per genome (median) | 39 s | 18 s | 17 s |

CDS by CDS, poa against PGA with close references:

| | CDS |
|---|---|
| placed by both | 3,398 |
| poa only | 307 (rps12 79, which PGA never places whole; ndhD 16, rpl2 14, rbcL 12) |
| PGA only | 450 |
| neither | 314 |

PGA's 450 break down as:
- **petB, petD and rpl16: 97.** poa models these three as single-exon genes in plastids. They are not in its plastid
  spliced set, so their 6-9 bp first exons are never placed. This is fixable.
- **The other 353:** for 225 of them poa's model is right once start and stop choice is allowed, so they are
  conventions more than errors (ycf2 49, ycf1 42, rps19 40, accD 29, ndhF 29, rpoC2 23, rpoA 23).

## petB, petD and rpl16 as spliced genes (2026-11-29, after this comparison)

poa now reconstructs plastid petB, petD and rpl16, with their 6-9 bp first exons. Work dir: `build/pltd_spliced`.
- **Templates:** built from RNA-edited loci of 89-94 DToL angiosperms. Those loci come from `seed.sh` runs with
  interim RefSeq templates, then `install_rna.sh`, then `rna_refs.py`; only these three genes' loci are installed.
- **Intron bound:** each gene's intron is bounded by `introns.tsv`, from half the shortest to 1.5 times the longest
  intron in the 13 RefSeq plastomes. This needs transsplice 0.3.5 (local build `build/ts035`, the tools in
  `tools035/`).

Rerun with `BIN=tools035 run_poa.sh poa_final2`; `summary.tsv` has the table below.

| | every exon placed | spliced | single-exon | start/stop choice | exact | not called | time |
|---|---|---|---|---|---|---|---|
| poa 0.3.4 | 3,705 | 473 | 3,232 | 4,084 | 3,526 | 0 | 41 s |
| poa, petB/petD/rpl16 spliced | 3,803 | 572 | 3,231 | 4,190 | 3,620 | 0 | 43 s |
| PGA, Amborella | 3,843 | 455 | 3,388 | 4,188 | 3,709 | 10 | 18 s |
| PGA, close reference | 3,848 | 461 | 3,387 | 4,105 | 3,739 | 78 | 17 s |

The first exon is right in 121 of the 137 annotated two-exon genes (37/50 petB, 42/45 petD, 42/42 rpl16), against
2/0/19 without the bound (interim templates) and none in 0.3.4.

Nothing else changed on the 53 plastomes. The single-exon count's 1 is an rpl16 its record annotates without exon 1.

Left:
- **petB's first exon:** 13 still go to an ATG-plus-codon 124-145 bp past the true exon in 8 of them; a pull
  towards the references' median intron would fix 9 of the 13.
- **petD:** 39-51 bp end differences against the annotation.
- **Annotation conventions:** 10 rpl16 and 8 petD records annotate the gene without its first exon.
- **Overall gap to PGA:** single-exon ends, mostly ycf1, ycf2, rps19, accD, ndhF, rpoC2 and rpoA.
