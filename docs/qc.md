# QC

`poa run` ends with a `pass`/`flag`/`fail` line per organelle, also
written to `<name>.qc.tsv`:

```
[poa] QC mito: pass -> Arabidopsis_thaliana.qc.tsv
[poa] QC pltd: flag (core_gene_pct<0.80) -> Arabidopsis_thaliana.qc.tsv
```

and without a GFA or the other organelle, e.g.
`[poa] QC mito: pass; not assessed: graph, cross_organelle`.

The rules, thresholds and reason strings are those of the dataset QC gate
(`qc_basic_stats`, the gate behind the DToL dataset's pass/flag/fail
counts): dead-end nodes (flag >0, fail >2), fragmented graphs (flag >=5,
fail >=10 disconnected pieces, not counting closed circles at genome
depth), no circular contig (flag), a contig file of unjoined graph
segments (flag), core genes present (flag <80%, fail <50%), genome size
more than 4 MADs from its genus (flag), and, with both organelles, the
share of one assembly aligning to the other (`minimap2 -x asm5`; flag
>15%, fail >35%). The parts that need a dataset - which genes are core
(present in 90% of DToL assemblies) and each genus's genome sizes - ship
with poa as reference data (`qc_basic_stats/reference/`), so a single
sample is judged the way the dataset judged its own assemblies.

The genus comes from the first word of `--name`
(`Arabidopsis_thaliana` -> Arabidopsis); `--genus` sets it. A genus with
fewer than 3 DToL assemblies is compared with the whole dataset, as the
dataset gate does. The graph checks need the GFA (gfatk is built into the binary), and
the cross-organelle check both organelles and minimap2 on the PATH; whatever
can't be checked is listed in the `not_assessed` column rather than
counted against the assembly.

With a mito GFA, `poa run` also runs the low-depth side-path check
(`qc_basic_stats 06`, in `tables/low_depth_paths.tsv`). A flagged graph
gets a "linearisation uncertain" note in the contig GFF.
