# Benchmarks of poa 0.3.4 (28 November 2026)

What `reports/benchmark_0.3.4.typ` is made from, in the order it was run. Tools: `build/check034/tools`
(orfedit 0.2.2, transsplice 0.3.4, gfatk 0.7.0, built from the release commits), linked for the
`rnaedit` harness as `build/rnaedit/rel034/bin`; poa from `src/` at tag 0.3.4.

| step | command (from) | output |
|---|---|---|
| poa as shipped, one thread, mito only, 19 RefSeq mitogenomes + PMGA's 12 DToL assemblies | `bq -a 1-31 -n 1 -- ./run_poa.sh b034_t1` (here; `genomes.tsv`) | `build/rnaedit/pilot/b034_t1/`, `time/` |
| run time against PMGA | `python3 bench034/timing.py` (from `build/`; `time/*.txt` + `build/pmga/runtime.tsv`) | `timing.tsv` |
| PMGA scorers, as shipped and PMGA itself | `./score_pmga.sh b034_ship poa:b034_t1`; `./score_pmga.sh pmga034 pmga:out pmga:editing_sites.tsv` | `logs/sc034_*.out` |
| angiosperms, genus held out (19 RefSeq, 111 DToL with RNA) | `./submit_heldout.sh` (33 chunks, `build/rnaedit/pilot/cv_sites3.sh`, BIN=rel034, KN=1.5 NV=10) | `pilot/ang_gR34`, `pilot/ang_rR34` |
| their scores, and the 24 Nov runs again | `./score_all.sh` (job `sc034_held`) | `logs/sc034_held.*.out`, `heldout_angio.tsv` |
| RNA, the five assemblies | `build/rnaedit/pilot/p5_assess3.sh pmga_as` / `b034_t1` (and `ang_rR34_p5` in score_all.sh) | `pilot/assess.*.log`, `*.introns.tsv` |
| plastid-derived genes | `./run_transfer.sh NAME MITO PLTD` (Liriodendron, Arabidopsis; BLAST 2.16.0) | `transfer/` |
| fern, horsetail, clubmoss held out | `build/rnaedit/pilot/remeasure034.sh` | `pilot/assess*.{fern,hs,ly}_cv034.log` |
| exon placement, each RefSeq genome left out | `build/exon_impl/loo_tjp.sh r034 .../check034/tools/transsplice`, then `loo_eval.py r034=loo_r034 w7=loo_w7` | `loo_eval.tsv`, `loo_eval.txt` |
| gene ends, 19 mitogenomes + 13 plastomes | `M=ends/psbf build/rnaedit/ends/run_m.sh r034p` with poa's options, `score.py psbf_a2 r034p` | `ends_r034p.txt` |
| planted-indel recall | `build/recall/run_rel034.sh` | `build/recall/results_rel034.txt` |
| the report's tables | `python3 make_report_data.py` | `reports/data/bench034/` |

`build/rnaedit/cv.py` was brought up to poa 0.3.4 before the held-out runs (the old copy is
`cv.pre034.py`): it now passes `--trans-junction-penalty` (poa since 0.3.2) and reconstructs
mito rpl2 again in one frame where poa 0.3.4 does (`reconstruct.truncated_forms`).

`build/rnaedit/pilot/prot_score.py` read PMGA's spliced proteins wrongly (their headers are
`gene_join{[a:b](+),...}`, not `gene_[a:b](+)`), so it counted 40 of 153 as not called; fixed
2026-11-28 and PMGA's proteins scored again (`sc034_pprot`). The protein-by-protein table is not
in the report: poa's `protein` column is the profile alignment, not the whole CDS's
translation, so a same-length comparison is unfair to it. The report says only that PMGA's
proteins carry no edits (0 of 1,246 edited residues in its 124 same-length proteins).

Logs: every job's LSF log and cv.py log is in `logs_034.tar.gz`; the score logs
`make_report_data.py` reads are kept loose (`logs/sc034_*`, `build/rnaedit/logs/sc034_pprot.*`).
Then `typst compile reports/benchmark_0.3.4.typ`.
