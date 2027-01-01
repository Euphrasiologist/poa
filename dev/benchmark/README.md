# Benchmarks behind reports/benchmark_0.3.4

A record of the scripts and small tables, as run on the Sanger farm (2026-11-28/29). Paths are those of the farm and
of `build/`, which is not in the repository (runs, logs and the PMGA and PGA outputs stay there). They are not part of
the package.
They ran the Python poa, which is in the repository's history up to tag 0.4.0.

- `bench034/`: poa 0.3.4 against PMGA on 22 angiosperm mitogenomes, plus poa's held-out tests (angiosperms with
  RNA-seq, ferns, horsetails, clubmosses, exon placement, gene ends, recall). See its README;
  `make_report_data.py` writes `reports/data/bench034/`.
- `pltd_bench/`: poa against PGA on 53 RefSeq angiosperm plastomes, one per order, none of a genus in poa's
  references. See its README. `PGA.nodollar.diff` is the one change made to PGA: `$` is dropped from its
  temp-file name characters, which the shell expanded in BLAST commands, emptying about 1 run in 5.
- `pltd_spliced/`: petB, petD and rpl16 made plastid spliced genes.
  - `seed.sh`: poa runs on the 111 DToL angiosperms with interim RefSeq-built templates.
  - `install_rna.sh`: `dev/rna_editome/rna_refs.py` on those runs, the three genes' RNA-edited loci installed into
    `trans_splicing/reference/plastid/raw_rna/`, templates rebuilt.
  - `three_genes.py`: their editing held out, single-exon against spliced.
- the held-out harness is `dev/rna_editome/cv.py` (brought up to poa 0.3.4: the trans-junction cost, rpl2's in-frame pass).
