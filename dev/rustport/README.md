# Rust port: golden set and parity checks

The Rust port of `poa run` must write what the Python poa writes, byte for byte. This directory
holds the harness. Outputs go to `build/rustport/` (not in git).

The baseline is a frozen copy of poa's source at commit 695503d (0.3.5 plus the install fixes),
made with `git archive`. The tools are frozen too:
- in `build/rustport/tools/`: orfedit 0.2.2, transsplice 0.3.5 (built from its release tag) and
  gfatk 0.7.0;
- in `build/pkgenv`: HMMER 3.4 and tRNAscan-SE 2.0.12, which runs Infernal 1.1.5;
- BLAST+ 2.16.0, for the transfer cases.

- `make_cases.py` writes `build/rustport/cases.tsv`, one poa run per line:
  - the bundled Arabidopsis test data, with graphs;
  - the 19 RefSeq angiosperm mitogenomes, mito only;
  - the 53 RefSeq plastomes of the PGA comparison, plastid only;
  - DToL assemblies sampled by lineage (seed 2026), both organelles with their graphs;
  - 20 of those again from the FASTA alone;
  - 10 again with `--cross-search --cross-align`.
- `run_case.sh TAG`: case `$LSB_JOBINDEX` of `cases.tsv` through the frozen poa, one thread.
  It writes `golden/TAG/CASE.md5`, with path, md5 and bytes for every output file except
  `logs/` (timings and absolute paths), plus the exit status. It also writes `golden/TAG/CASE.tar.gz`,
  the outputs themselves.
- `compare.py DIR_A DIR_B` compares two sets of manifests: the cases compared, those that differ,
  and the differing files. It normalises one thing. orfedit 0.2.2's `scan-batch` writes its
  per-FASTA blocks in `HashMap` order, which is seeded afresh in each process. So in a run with
  both organelles, the mito and plastid blocks of `edited_gene_calls.tsv`, `predicted_edits.tsv`
  and `frameshifts.tsv` can come out either way round. Those three files are compared again with
  their rows sorted stably by organelle; every other difference still counts.
- `parity_hmm.sh`: for one genome (line `$LSB_JOBINDEX` of `build/rustport/genomes.tsv`), checks
  mmhm against HMMER/Infernal with poa's own options. For each check it writes whether the tables
  are identical, and the time each tool took, to `parity/GENOME.tsv`. The checks are:
  - `nhmmscan` of the organelle's oatkDB family database (gene calling);
  - `nhmmscan` of the other organelle's database (`--cross-search`);
  - `nhmmer` of the rRNA models (`-E 1e-5 --w_length 3878`, as poa);
  - `tRNAscan-SE -O -I --mid`, with Infernal and then with mmhm's `cmsearch`/`cmscan` links;
  - `mmhm-trnascan` (mmhm's port of tRNAscan-SE, which the Rust port links) with the same options.
  Gzipped genomes are decompressed first. Comment lines (`#`) of the tables are left out of the
  comparison: they hold the program name, the paths and the date.
- `build_mmhm.sh REV` builds mmhm and mmhm-trnascan at a commit (from `git archive`, so uncommitted
  edits in the mmhm checkout are left out) into `build/rustport/tools/mmhm-REV/`.
- `build_poa_rs.sh` builds and tests the Rust port (`rust/`) and freezes the binary as
  `build/rustport/tools/poa-rs-<md5>`.
- `hybrid.py run ARGS` runs the frozen Python poa with the stages named in `$POA_RS_STAGES` swapped
  for the Rust port's (`$POA_RS stage NAME`), so each ported stage is checked inside a real run.
  `run_case.sh` uses it when `POA_ENTRY` points at it.
- `stage_times.py OUT.tsv TAG...` tabulates the stage times poa prints and each run's peak memory
  from the golden outputs, and sums them per tag.
- `keep_work.sh DIR` runs a case as `run_case.sh` does but keeps the whole output, `work/` included, in
  `DIR/CASE/`: the inputs of a stage being ported, so that `poa stage NAME --work` on a copy can be diffed with
  the Python's outputs before the golden run.
- `gff_diff.sh BIN DIR...` does that for the GFF export: on each fixture it runs `BIN stage gff-export` with the
  Python's results moved aside, diffs the two result trees into `DIR/gff.diff`, and puts the Python's back.

Record the golden set twice (tags A and B) and compare the two: what poa writes must not depend
on the run before it can be a target.

Results (2026-12-30), on poa at 695503d:
- The golden passes A and B agree on all 191 cases. 167 are byte-identical; the other 24 match
  once orfedit's block order is normalised.
- mmhm at e1995cd: on all 250 genomes, mmhm writes the same tables as HMMER 3.4 and Infernal 1.1.5
  for each of the five checks (1,250 checks), and mmhm-trnascan the same GFF as tRNAscan-SE.
  (A first run, on mmhm 019cc59, agreed on the four checks it had, but ran `nhmmer` at `-E 1e-6`,
  not poa's 1e-5.) HMMER's `nhmmer` won't read a gzipped target with more than one query, hence
  the decompression.
- Summed over the 250 genomes on one thread, mmhm took 1.1 to 1.4 times less time than
  HMMER/Infernal (nhmmscan 6,973 s against 5,248 s; tRNAscan-SE 457 s, mmhm-trnascan 382 s).

Step 2a (2026-12-30), gene calling in Rust (`rust/`: `poa stage nhmmscan|trnascan|rrna|combined-gff|gene-calls`,
on mmhm e1995cd and mmhm-trnascan): all 191 cases through `hybrid.py` with the five stages in Rust
(`POA_RS_STAGES=nhmmscan,trnascan,rrna,combined_gff,gene_calls`, tag `hybrid_2a`) against golden A: 170
byte-identical, 21 identical but for orfedit's block order, 0 differ. 118 cases ran on binary `poa-rs-ac902ec4`, the 73
rerun ones (below) on `poa-rs-794f94e4`, which runs each tRNA scan in a child process (`poa tRNAscan-SE ARGS`), as the
Python poa runs tRNAscan-SE. `stage_times.py` sums the stage times poa prints, over the 191 runs (not in one job, so
only a rough guide): nhmmscan 7,719 s on the Rust port against 8,696 s, tRNA 459 against 604 s, rRNA 372 against 516 s.
Peak memory goes up in every case, by 202 to 429 MB (median 1.43 times; median 1,150 MB against 816 MB, highest
1,487 MB against 1,110 MB). mmhm's `nhmmscan` configures every model of the oatkDB database up front and keeps them
in memory, with a pool of matrices of at least 64 MiB a thread (`ScanDb`, src/pipeline/nhmmscan.rs); HMMER reads
the pressed database model by model.

A harness bug, found and fixed during Step 2b: `run_case.sh` read each line of `cases.tsv` with `IFS=$'\t' read`.
A tab in IFS counts as white space, so runs of tabs collapsed and empty fields were dropped. The 53 plastome cases
(empty mito columns) thus ran their plastome as `--mito`, and the 20 FASTA-only cases ran with the plastid FASTA
as `--mito-gfa`. The other 118 cases were read correctly. The line is now split on `\x1f`; the 73 cases were
recorded again for A, B and `hybrid_2a`, and the results above are from the corrected runs.

One case stood out in Step 2a's times: `dtol_Saxifraga_oppositifolia` (523 kb mito in 3 contigs, 152 kb plastid) took
1,461 s in the Rust nhmmscan against 43 s in HMMER's, and 878 s in Step 2b's run; no other case was more than 1.5 times
slower. The job was waiting, not computing: LSF's accounting gives 84 s of CPU in 2,031 s (2a, node-13-21) and 93 s in
2,259 s (2b, node-13-07), about what golden A's run used, and the mmhm CLI scans this genome in 15 s. In Step 2c's run
nhmmscan took 38 s (A: 43 s) and the whole run 115 s (A: 183 s; 87 s of CPU).

Step 2b (2026-12-30), RNA editing in Rust (`poa stage editing`: editing/scan.py, with orfedit 0.2.2 as a library;
the editing profiles and the DToL frameshift table are embedded in the binary and unpacked on first use to
`~/.cache/poa/pipeline-<hash>/`, or read from `$POA_PIPELINE_DIR`): all 191 cases with the six stages in Rust (tag
`hybrid_2b`, binary `poa-rs-010f0e95`) against golden A: 171 byte-identical, 20 identical but for orfedit's block order,
0 differ. Editing took 532 s summed against 665 s in A; on the 45 cases where Python's took 5 s or more, 175 s against
274 s (one thread; separate jobs, so a rough guide). Smoke set first (tag `hyb_smoke2b`, cases 1, 17, 21, 76, 89, 101,
114, 151, 159: Arabidopsis, a RefSeq mitogenome, a plastome alone, two mosses, a liverwort, a fern, a horsetail and a
lycophyte, between them every lineage and the auto detection of fern, horsetail and lycophyte): 9 of 9 match.

Step 2c (2026-12-30), spliced genes in Rust (`poa stage trans-splicing`: trans_splicing/reconstruct.py, with
transsplice 0.3.5 as a library, run in this process; its exon templates, 1,284 files, are embedded as the editing
profiles are, and `poa pipeline-dir` unpacks them and prints where, which `build_poa_rs.sh` runs once after freezing
so that the jobs don't all unpack them): all 191 cases with the seven stages in Rust (tag `hybrid_2c`, binary
`poa-rs-22010efe`) against golden A: 171 byte-identical, 20 identical but for orfedit's block order, 0 differ. The
spliced-gene stage took 8,339 s summed against 8,682 s in A (faster in 85 cases, slower in 61): transsplice's
alignments, the same code in both, are nearly all of it. The whole runs took 22,279 s against 32,645 s. Smoke set first
(tag `hyb_smoke2c`, cases 1, 17, 21, 76, 79, 89, 101, 109, 114, 151, 159: Step 2b's nine, which between them have
plain, editing-site, moss, stop read-through and fern junction-slide batches, plus Carex arenaria and Stuckenia
filiformis, where the rpl2 short-form rerun is not taken): 11 of 11 match.

Step 2d (2026-12-30), the GFF export in Rust (`poa stage gff-export`: gff_export/build_gff.py, with
common/organelle_origin.py's plastid-derived and mito-derived test; `rust/src/gff/`). Fixtures first: seven cases
kept whole by `keep_work.sh` (`build/rustport/dev2d/`: Arabidopsis, a RefSeq mitogenome, a plastome alone, a liverwort
and a fern with graphs, an angiosperm from the FASTA alone, and Carex nigra with transfers), diffed by `gff_diff.sh`:
7 of 7 identical, and the counters the stage logs (copies, partial copies, edited, reconstructed, repeat copies,
absent introns, genes across the origin, rejected cis reconstructions, plastid-derived calls, transfer regions) the
same in each. Then all 191 cases with the eight stages in Rust (tag `hybrid_2d`, binary `poa-rs-2a28dd09`) against
golden A: 171 byte-identical, 20 identical but for orfedit's block order, 0 differ. The stage took 199 s summed in A
(at most 10 s) and 0 or 1 s per run in Rust. pandas sorts with numpy's quicksort, which need not keep the order of
equal keys; the port sorts stably. Where that could matter (two equally strong hits at one locus, on different
strands or with different tRNA names), no case in the set differs.

Step 2e (tRNAs, "as step 0 decides"): done within Step 2a, whose `trnascan` stage runs mmhm-trnascan.
