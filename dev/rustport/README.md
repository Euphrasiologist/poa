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

Record the golden set twice (tags A and B) and compare the two: what poa writes must not depend
on the run before it can be a target.

Results (2026-12-30), on poa at 695503d:
- The golden passes A and B agree on all 191 cases. 173 are byte-identical; the other 18 match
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
(`POA_RS_STAGES=nhmmscan,trnascan,rrna,combined_gff,gene_calls`, tag `hybrid_2a`, binary `poa-rs-ac902ec4`) against
golden A: 174 byte-identical, 17 identical but for orfedit's block order, 0 differ. Summed over the 191 runs (not in
one job, so only a rough guide), the three scans took 5,933 s on the Rust port against 8,188 s (nhmmscan 6,169 against
6,911 s, tRNA 420 against 768 s, rRNA 344 against 509 s). Peak memory went up: median 665 MB against 361 MB, highest
1.47 GB against 1.11 GB. mmhm's `nhmmscan` configures every model of the oatkDB database up front and keeps them
in memory, with a pool of matrices of at least 64 MiB a thread (`ScanDb`, src/pipeline/nhmmscan.rs); HMMER reads
the pressed database model by model.
The tRNA stage then moved each scan into a child process (`poa tRNAscan-SE ARGS`), as the Python poa runs
tRNAscan-SE; the *Arabidopsis* case on that binary (`poa-rs-794f94e4`) is byte-identical too.
