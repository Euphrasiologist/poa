# Rust port: golden set and parity checks

The Rust port of `poa run` must write what the Python poa writes, byte for byte. This directory
holds the harness. Outputs go to `build/rustport/` (not in git).

The baseline is a frozen copy of poa's source at commit 695503d (0.3.5 plus the install fixes),
made with `git archive`. The tools are frozen too:
- in `build/rustport/tools/`: orfedit 0.2.2, transsplice 0.3.5 (built from its release tag) and
  gfatk 0.9.0 (the GitHub release's static binary; gfatk 0.7.0 until 2026-12-31, see below);
- in `build/pkgenv`: HMMER 3.4 and tRNAscan-SE 2.0.12, which runs Infernal 1.1.5;
- BLAST+ 2.16.0, for the transfer cases.

The golden set (`golden/A`, recorded twice, `golden/B`) was re-recorded on 2026-12-31 with gfatk 0.9.0,
which poa now pins (Step 3 reads gfatk as a library). The two recordings agree: 191 cases, 161 identical,
30 identical but for orfedit's block order, 0 differ. Against the gfatk 0.7.0 recording, 97 cases differ, all
in `NAME.qc.tsv` and all in one column: `n_fragment_subgraphs`, in 158 organelle rows (156 from 1 to 0, one 3 to 2, one 2 to 1),
because gfatk 0.9.0's `stats` calls a subgraph circular when a closed walk runs through it. No QC status
or status reason changes. The gfatk 0.7.0 recording is kept as `golden/A070` until this is written up.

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
kept whole by `keep_work.sh` (`build/rustport/dev2d/`, removed after Step 3; `keep_work.sh` makes them again: Arabidopsis, a RefSeq mitogenome, a plastome alone, a liverwort
and a fern with graphs, an angiosperm from the FASTA alone, and Carex nigra with transfers), diffed by `gff_diff.sh`:
7 of 7 identical, and the counters the stage logs (copies, partial copies, edited, reconstructed, repeat copies,
absent introns, genes across the origin, rejected cis reconstructions, plastid-derived calls, transfer regions) the
same in each. Then all 191 cases with the eight stages in Rust (tag `hybrid_2d`, binary `poa-rs-2a28dd09`) against
golden A: 171 byte-identical, 20 identical but for orfedit's block order, 0 differ. The stage took 199 s summed in A
(at most 10 s) and 0 or 1 s per run in Rust. pandas sorts with numpy's quicksort, which need not keep the order of
equal keys; the port sorts stably. Where that could matter (two equally strong hits at one locus, on different
strands or with different tRNA names), no case in the set differs.

Step 2e (tRNAs, "as step 0 decides"): done within Step 2a, whose `trnascan` stage runs mmhm-trnascan.

Step 3a (2026-12-31), the graph stages in Rust (`poa stage unitig-map|linearization-qc|low-depth-paths`:
unitig_coords/unitig_map.py and linearization_qc.py, qc_basic_stats/low_depth_paths.py): all 191 cases with 11 stages
in Rust (tag `hybrid_3a`, binary `poa-rs-dad41b8c`) against golden A (gfatk 0.9.0): 162 byte-identical, 29 identical
but for orfedit's block order, 0 differ. All 99 cases with a graph ran the unitig map and the low-depth paths.

Step 3b (2026-12-31), transfers and the QC table in Rust (`poa stage transfers|sample-qc`). transfers.py's
`--cross-search` runs mmhm's nhmmscan with the other organelle's oatkDB models; its `--cross-align` runs mmat 0.4.0's
dc-megablast as a library in place of BLAST+ `blastn`, one query at a time, with the Python's filters (E-value 1e-10, 50
targets, length >= 100, identity >= 0.8). sample_qc.py reads gfatk 0.9.0's `stats` as a library, and its reference
tables (core genes, genus sizes) are embedded with the others; it still runs `minimap2 -x asm5` for the
cross-organelle check, and without minimap2 lists that check under `not_assessed`, as the Python does. All 191 cases
with 13 stages in Rust (tag `hybrid_3b`, binary `poa-rs-8390d8ac`): 162 byte-identical, 29 identical but for orfedit's
block order, 0 differ. In the 10 cross cases `tables/organelle_transfers.tsv` and the GFFs' transfer regions are
identical, so mmat found what blastn found there.

Step 3c (2026-12-31), `poa run` itself in Rust: rust/src/run.rs (run.py: staging the inputs, the stages in order in
this process, each with its output and that of the programs it runs sent to `logs/<stage>.log` by `dup2`, the
failure test on each log, the copies to OUTDIR, the summary lines) and rust/src/origin.rs (common/origin.py: genes
across a circular contig's origin, the origin moved, the outputs mapped back). `run_case.sh` runs it with
`POA_BIN=tools/poa-rs-...`, with no Python at all. The first full run (tag `rust_3c`, binary `poa-rs-6db421ae`)
matched in 188 cases. The other 3 (dtolfa_Asplenium_scolopendrium, dtolfa_Harpanthus_flotovianus and
dtolfa_Scrophularia_vernalis, all with the origin moved) each had one or two e-values written differently in
`tables/gene_calls.tsv`, e.g. `2.1e-227` against the Python's `2.1000000000000002e-227`. Mapping the tables back reads
them with pandas and writes them out again, and pandas' `read_csv` parses floats with its own `precise_xstrtod`, which
adds up to 17 digits in a double and scales by one power of ten: not correctly rounded in 22% of 200,000 random cells,
which `to_csv` then writes in full. The port now reads such cells as pandas does (`pyfmt::pandas_float`, a port of
pandas 2.3.3's tokenizer.c and its inf fallback, tested on 420 cells read by pandas in rust/tests/data/pandas_floats.tsv,
305 of them not correctly rounded). Rerun (tag `rust_3d`, binary `poa-rs-5aad5444`): 162 byte-identical, 29
identical but for orfedit's block order, 0 differ. Nine cases move an origin (two RefSeq plastomes and seven DToL
assemblies run from the FASTA alone); 41 more find a gene across an origin but keep it split because they have a
graph.

Summed over the 191 runs (separate jobs, so a rough guide; `stage_times.py`), whole runs took 17,205 s in Rust against
28,054 s in Python: nhmmscan 7,081 against 8,428 s, tRNAs 516 against 634 s, rRNA 400 against 556 s, editing 506
against 1,476 s, spliced genes 8,234 against 9,848 s. Peak memory is higher, median 1,150 MB against 816 MB, highest
1,529 MB against 1,110 MB (mmhm's `ScanDb`, Step 2a). Where the Rust `poa run` differs from the Python's on purpose:
`--cross-align` needs no BLAST+; a missing input exits with status 2 and a usage message from clap, as click does.
The only program it runs is minimap2, for the QC table's cross-organelle check (tRNAscan-SE is the binary's own hidden
`tRNAscan-SE` command).

Step 4 (2026-12-31), the dataset-scale stages: not ported, as the plan has it ("optional external tools for now,
ported later if wanted"). They are the hand-run scripts over a whole dataset of `data/{mito,plastid}/<Species>/`
assemblies, not part of `poa run`: `qc_basic_stats/src/01-05` (gfatk stats, seqkit, gfatools, the gene matrix, the
core-gene list and the dataset QC gate, which judges each assembly against the rest of the dataset) and
`linearize/src/01-07` (gfatk linear; read recruitment with minimap2 and samtools, GraphAligner and gfatk resolve on
the targets that oatk could not resolve; promotion and reannotation). They stay in the Python package and call those
programs as before, and the Python `poa check` still lists them. `qc_reference.py` (the core genes and genus sizes
`poa run` embeds) is reference building, which stays in Python by the plan. Porting them would mean a golden set at
dataset scale, and for tier 2 of linearize a run over the raw reads (about 24 TB for the DToL set); they would still
need minimap2, samtools and GraphAligner.

Step 4b (2026-12-31 to 2027-01-01), the dataset-scale stages after all, as `poa dataset` (rust/src/dataset/:
table.rs emulates the pandas record tables, qc.rs is qc_basic_stats 01-05 and qc_reference, linear.rs linearize 01,
02 and 04, promote.rs 05-07, resolve.rs 03 and `_resolve_one.sh`). gfatk 0.9.0 runs as a library (its `resolve`
feature); seqkit fx2tab -g, gfatools gfa2fa and samtools fasta -F 0x904 are replaced by own code. The harness is in
`dataset/`:
- `py_golden.sh TAG` and `rs_golden.sh TAG POA [THREADS]`: the read-only steps over the whole
  plant_organellar_database (node-local root, data/ and meta/ symlinked), plus a `--species-list --force` rerun of
  01-03 and linear on 10 species; `compare_dataset.py PY.tar.gz RS.tar.gz [NOSIMD_DIR]` compares the tarballs.
  Tags py1 (Python, 49 min on one core) and rs2 (binary poa-rs-2683a998): 2,900 files, 2,896 byte-identical, 4
  identical to the Python with numpy's SIMD sort off (the core-gene tables' tie order; numpy 2.5.3 sorts with
  x86-simd-sort on AVX2, so the Python's order depends on the CPU; py1_nosimd/ holds the Python's tables with
  `NPY_DISABLE_CPU_FEATURES="X86_V3 X86_V4"`, as py1's own check used pre-2.4 feature names), 0 differ.
- `mut_golden.sh TAG POA`: restore, promote and reannotate on a farm of copied species (`mut_species.tsv`, 44
  entries set up by `mut_farm.py` to reach every branch), seven steps per side. Tag mut1: both trees identical
  afterwards, every stdout and promotion log identical.
- `resolve_golden.sh TAG POA [THREADS]`: resolve-one against `_resolve_one.sh` on read subsets (Carlina vulgaris
  plastid, 60,000 reads; Mertensia maritima mito, 200,000). Tag res1: segment FASTA, recruited reads (1,934 and
  21,858), extract log and circuits identical, and the circuits equal the gfatk 0.9.0 binary's on poa's GAF;
  GraphAligner's own GAF differed in 29 of 983,704 Mertensia alignments (equal-scoring placements on repeat copies,
  broken differently by its threads).
- `bench_dataset.sh TAG POA`: wall time and memory of the read-only steps, the Python against the binary, one node,
  page cache warmed first. Tag bench2 (node-13-07, poa-rs-4ca499a3): all six steps 843 s in the Python, 144 s with
  poa on 1 thread, 54 s on 4 (table in docs/dataset.md). A failed step is recorded, not fatal: bench1 stopped when
  the Python's linear step hit its 120 s gfatk limit on Bolboschoenus maritimus' mito graph (a slower node).
  bench2 showed poa's linear holding every sequence until the end (704 MB); it now writes each FASTA in the
  parallel map. Tag rs3 (poa-rs-05b9a8ab, that fix): again 2,900 files, 2,896 identical, 4 core-gene tables equal
  to the Python with SIMD off, 0 differ; linear's peak 74 MB on 4 threads. rs_golden records each step's peak RSS.
A first rs_golden run sat 16 minutes at no CPU on one node (Lustre reads in `cl_sync_io_wait`); the script now prints
the poa process's state once a minute. The Python side runs a frozen copy (`PYSRC`, default
build/rustport/src_dataset/src), made once from the last commit with the Python:
`git archive 4354a8f src/poa/__init__.py src/poa/pipeline/{__init__.py,common,qc_basic_stats,linearize,unitig_coords} | tar x -C build/rustport/src_dataset`.

Step 5 (2026-12-31), the 0.4.0 release prep. The crate uses mmhm 0.1.5 and mmhm-trnascan 0.1.0 from crates.io in
place of the local path, and gains `poa check` (rust/src/check.rs: minimap2, the only program it can run, and the
embedded references unpacked into the cache), a SIGPIPE reset so `poa check | head` ends quietly rather than
panicking in `println!`, and rust/tests/cli.rs (help and version, check, the closed pipe, a missing input). Built and
tested as `build_poa_rs.sh` (30 lib tests and 4 CLI tests in release, the lib tests in debug), frozen as
`poa-rs-80637193`, pipeline hash 9cb906ef0a8977ce as in Step 3. Rerun on that binary (tag `rust_040`): 191 compared,
162 byte-identical, 29 identical but for orfedit's block order, 0 differ. `bench_speed.sh` timed the Python poa 0.3.5
and the binary in one job on one node, one thread, five cases (the README's table): 1.5 to 5.6 times faster, peak
memory 34 to 72% higher. Releases: cargo-dist 0.34.0 (`dist-workspace.toml` at the repo root, `members =
["cargo:rust"]`), targets aarch64-apple-darwin, x86_64-apple-darwin and x86_64-unknown-linux-gnu; no Windows, as mmat
uses Unix file APIs. Each archive holds `poa`, README.md, CHANGELOG.md, LICENSE (MIT), rust/LICENSE-GPL-3.0 and
rust/NOTICE (what the binary embeds and under which licence). A local `dist build` gave an 8.0 MB tar.xz with a 19 MB
binary that needs glibc 2.34. `.github/workflows/rust.yml` runs `cargo test --locked` on Linux and both macOS runners,
plus `cargo check` on Rust 1.91: mmat 0.4.0 declares rust-version 1.91, which a clean-clone dry run found (the crate
first said 1.89). `recipe/` builds the binary with `cargo install` for bioconda (on hold).

Step 6 (2027-01-01), the Python pipeline removed. What is left in `src/poa` is the 24 files the reference builders
import (the five builder scripts, `frameshift_reference` and `column_mask` with the modules under them), with 44 of the
Python tests. The reference data moved to `data/` and `data/pipeline/` with `git mv`, the paths inside kept, so build.rs
packs the same archive: build 8 gave the same hash (9cb906ef0a8977ce) and a release binary byte-identical to
build 7's (poa-rs-05b9a8ab), with every test passing. The harnesses keep running the Python from frozen copies: `src_golden/`
(695503d) for `poa run`, `src_dataset/` (4354a8f) for the dataset scripts.
