# Changelog

## Unreleased

- `poa dataset`: the stages run on a whole dataset, in Rust. These are the QC gate
  (`qc_basic_stats` 01-05) and the reference `poa run` scores samples against (`qc-reference`).
  They also cover linearising the assembly graphs (`linear`, `resolve-targets`, `resolve`,
  `resolve-one`, `resolve-summary`) and promoting resolved genomes into the dataset (`restore`,
  `promote`, `reannotate`). On the plant organellar dataset (1,458 species), 2,896 of the 2,900
  files written are byte-identical to the Python scripts'. The other 4 are the core-gene tables:
  their order among genes of equal prevalence is numpy's sort, which in the Python depends on
  the CPU (x86-simd-sort with AVX2). poa uses numpy's scalar order on every CPU, which is
  identical to the Python's with numpy's SIMD sort turned off. `restore`, `promote` and `reannotate`
  leave the same tree and logs as the Python on 44 species set up to reach every branch.
  `resolve-one` writes the same recruited reads and circuits as `_resolve_one.sh`. gfatk resolve
  runs as a library, and samtools is no longer needed. The six steps that only read the dataset
  take 54 s on 4 threads, against 843 s for the Python scripts on the same node. See
  docs/dataset.md.
- `poa check` reports GraphAligner and oatk's pathfinder too, the programs `poa dataset` runs.
  When minimap2, GraphAligner or pathfinder is not on PATH, `poa dataset` and `poa check` look for
  it where the Python poa did.
- The Python pipeline is removed: `poa run` and the dataset stages in Python, their tests, the
  smoke test and `install.sh`. It is at tag 0.4.0, and the modules' READMEs are kept in
  docs/modules/. What stays in `src/poa` is the Python that builds the references, as the
  `poa-references` package (install it editable; docs/python.md), with its 44 tests.
  `frameshift_reference` and `02_bootstrap_refine.py` read `poa run`'s per-sample tables joined.
- The reference data moved from `src/poa/data/` and `src/poa/pipeline/*/reference/` to `data/`
  and `data/pipeline/`. The files inside are unchanged, so the embedded archive and its cache
  directory are the same as 0.4.0's.

## 0.4.0 (Parablechnum)

poa is one Rust binary. `poa run` in Rust (`rust/`) writes what the Python
poa writes, byte for byte: on the 191 runs of the port's golden harness
(the Arabidopsis test data, 19 RefSeq mitogenomes, 53 RefSeq plastomes,
108 Darwin Tree of Life assemblies, 88 of them with their graphs, and 10
runs with `--cross-search --cross-align`), 162 are
identical and 29 differ only in the order of orfedit's mito and plastid
blocks, which varies from run to run in the Python poa too. It needs no
HMMER, tRNAscan-SE, Infernal, orfedit, transsplice, gfatk or BLAST+: they
run inside it, and the references are in it. Release binaries for Linux
x86-64 and macOS. The Python package stays, for development and for
building the references.

- `poa run` in Rust: gene calling (nhmmscan and nhmmer through mmhm 0.1.5;
  tRNAscan-SE through mmhm-trnascan 0.1.0, as a process of the binary's
  own), editing (orfedit 0.2.2), spliced genes (transsplice 0.3.5), GFF
  export, unitig coordinates, low-depth paths, transfers, the QC table
  (gfatk 0.9.0) and origin moves, all as libraries in one process.
- `--cross-align` aligns with mmat 0.4.0's dc-megablast in place of BLAST+:
  the same tables on the 10 golden runs that use it.
- The one external program left is minimap2, for the QC table's
  cross-organelle check; without it that check reads not assessed, as in
  the Python poa. `poa check` reports it and unpacks the references.
- Summed over the 191 runs on one thread, 17,205 s against the Python's
  28,054 s; median peak memory 1,150 MB against 816 MB.
- The dataset-scale stages (`linearize`, the dataset QC scripts 01-05)
  stay in the Python package, calling gfatk, minimap2, samtools and
  GraphAligner as before.
- The Python poa is 0.4.0 too, with the changes below.

- gfatk 0.9.0 (`environment.yml`, `install.sh`, the recipe). Its `stats`
  calls a subgraph circular when a closed walk runs through it, reading
  each link on a consistent strand; 0.7.0 followed links only as written
  and called most organelle subgraphs not circular. The QC table's
  `n_fragment_subgraphs` (in `poa run` and the dataset gate) counts every
  subgraph but closed circles near the median depth, so it falls: on the
  180 graphs of the Rust port's test set, 144 subgraphs are now circular
  and 143 graphs count fewer fragments (mostly 1 -> 0). Nothing else poa
  reads from `gfatk stats` changed, and `resolve` is byte for byte the same.
- `environment.yml` pins graphaligner 1.0.17: 1.0.20 needs a protobuf
  built for python <= 3.9, and the environment did not solve with it.
- `install.sh` installs gfatk, orfedit and transsplice into the active
  conda environment (`cargo install --root $CONDA_PREFIX`), else
  `~/.cargo/bin` as before.
- README: install steps that work while bioconda lacks those three (an
  environment without them, Rust >= 1.85 from rustup, `install.sh`),
  tested from a fresh clone on Linux x86-64 through `poa check` and a run.

## 0.3.5

Plastid petB, petD and rpl16 are spliced genes, with their first exon of
two or three codons, which poa had never modelled. Their templates bound
their intron, which transsplice 0.3.5 reads. On 53 RefSeq angiosperm
plastomes outside poa's references, CDS with every exon placed 3,705 ->
3,803 of 4,469; against PGA's 3,848, and level with it allowing for start
and stop choice (`reports/benchmark_0.3.4`, section 7). Needs transsplice
0.3.5 (`environment.yml`, `install.sh`); with an older one the three stay
single-exon genes and poa says so.

- Plastid petB, petD and rpl16 are spliced genes. Their first exon, 6-9
  bp, was never in the model: poa corrected them as single-exon genes, and
  on 53 RefSeq angiosperm plastomes outside its references (one per order)
  placed none of the 141 first exons annotated (petB, petD and rpl16 every
  exon placed: 1 of 161 -> 99). Their exon templates are built
  from RNA-edited loci of 89-94 Darwin Tree of Life angiosperms, as the
  other plastid spliced genes' are (`trans_splicing/reference/plastid/
  raw_rna/`), and each bounds its intron (`introns.tsv`: half the shortest
  to 1.5 times the longest in the 13 RefSeq plastomes), since a 2-codon
  slot matches as well at any ATG-plus-codon within transsplice's 5 kb
  search (exon 1 placed 1.4-4.8 kb from exon 2 without it). On those 53
  plastomes, CDS with every exon placed 3,705 -> 3,803 of 4,469 (spliced
  473 -> 572 of 744), exon 1 right in 37/50 petB, 42/45 petD and 42/42
  rpl16 where annotated, and nothing else changes. Needs transsplice 0.3.5;
  with an older one the three stay single-exon genes (a warning). A lineage
  with plastid references of its own keeps them single-exon genes on its
  own editing profiles (`reconstruct.plastid_template`).
- `exon_profiles`: a plastid gene with no RNA-edited loci is built from the
  RefSeq plastomes (it was skipped).

## 0.3.4

Gene ends and copies: both inverted-repeat copies of a spliced plastid
gene get the corrected model; eudicot mitochondrial rpl2 is reconstructed
in its short form; fern and clubmoss plastid genes no longer run past
their own stop (held out, 49 genes to 4), and fern psbJ ends at its
edit-made stop; a gene that lost an intron is one CDS in the GFF. Unit
tests run on GitHub Actions, and `CITATION.cff` says how to cite poa.
Needs orfedit 0.2.2 and transsplice 0.3.4 (`environment.yml`,
`install.sh`); with older ones poa warns and handles fern stops as before.

- A spliced gene that has lost an intron is written with one CDS where
  the template has two exons. transsplice fills both slots from the one
  exon, end to end or sharing a codon (liverwort mito atp1 exons 2-3 in 34
  DToL assemblies, rps10 in 11, plastid atpF in 1), and the GFF had two CDS
  rows there: a shared codon was translated twice by anything joining
  them, and rows end to end said there was an intron. Such exons are now
  one CDS, with `introns_absent=2-3` on the gene; a liverwort atp1 with
  none of its introns is one 513-residue CDS. The proteins in the tables
  were already right.
- Fern and clubmoss plastid genes no longer run past their own stop.
  Held out by genus on 11 ferns, 49 plastid genes were called past a stop
  the RNA does not edit; now 4.
  - A profile whose references go on past a species' end had the gene's
    stop read through, as Gln by the U-to-C edit ferns make at stops or as
    a stop inside the gene, and the gene ran 2 to 35 codons to the next
    stop. Of the stop edits 0-30 columns from a plastid profile's end, none
    was in the RNA (34, all in such genes); from 30 columns on the RNA
    edits them (10 of 11 at 30-40), and in mitochondrial genes 15 of 18
    in the last 10. So for a lineage whose stops are read through, no
    plastid stop is read through in a profile's last 30 columns
    (`scan.PLASTID_STOP_EDIT_END_MARGIN`; orfedit 0.2.2
    `--stop-edit-end-margin`, and transsplice 0.3.4 for the last exon of a
    spliced gene). Plastid and mitochondrial genes run apart where needed.
  - Fern psbJ ends on CGA read as UGA, a stop made by a C-to-U edit, in all
    five genera, where the usual rule took it as the last Arg before a
    literal stop. Everywhere else that rule holds: the RNA kept such a
    codon in all 206 angiosperm, 23 clubmoss and horsetail and 45 other
    fern plastid genes. Fern psbJ now ends there
    (`lineage.EDITED_STOP_GENES`, orfedit 0.2.2 `--edited-stop`).
  - Fern RNA edits found / calls right are unchanged (81% / 81%
    single-exon, 77% / 84% spliced); calls right 3,836 to 3,841, of 4,732
    to 4,688. Clubmoss 5 to 2; horsetail and all mitochondrial genes are
    unchanged. 11 genes that now end at their own stop count as aligned
    below 99%, being shorter than their references. Left: ndhK in one
    genus (read through 30 columns from the end, among edits the RNA
    makes), and rpl20, rpl14 and psbZ in one genus each, ended by
    edit-made stops no rule tells apart. With an older orfedit or
    transsplice poa warns and reads stops as before.
- Mitochondrial rpl2's short form. In eudicots rpl2 ends about 40 codons
  into exon 2 (RefSeq Arabidopsis 349 residues, Nicotiana 331, Vitis 334;
  exon 2 66-133 bp), the rest of the protein encoded in the nucleus. The
  template is the long form of monocots and early-diverging angiosperms
  (about 550), so transsplice read a eudicot exon 2 on past its stop into
  the remnant of the old 3' end through a frame change: 123 of 714 native
  mito rpl2 on the dataset carried a frameshift call, and 24 of 26
  Brassicaceae (390 residues, exon 2 302 bp). A rpl2 with a frame change in
  exon 2 is now reconstructed again in one reading frame, reading no stop
  through, and taken when that gene is complete with exon 2 at most 200
  bp (`reconstruct.TRUNCATED_FORMS`). On the dataset that is 58 of 110, all
  eudicots (Brassicaceae, Lamiales, Solanum, Impatiens, Salix...), exon 2
  54-171 bp and 183-347 residues; Brassicaceae now 336 residues and exon 2
  132 bp. The other 52 (fragments, or a long exon 2 in one frame) keep
  their frame change, and no other gene changes.
- Both inverted-repeat copies of a spliced plastid gene get the corrected
  model. transsplice reconstructs one gene per name, and the second copy
  of ndhB and rpl2, and rps12's second set of exons 2-3, stayed `raw`, with
  exon ends a few to 30 bp off and no edit sites. In Arabidopsis, Daucus
  and Vitis, one copy of each was raw. Which copy got corrected swapped
  with where the contig started: between Arabidopsis' plastome and the
  same plastome started inside rbcL, 46 feature rows differed, and now 6,
  all the raw rps19 fragment at the repeat's edge. A raw copy on an exact duplicate of
  the reconstruction, forward or reverse-complemented, now gets the same
  model with its edits mapped across and `repeat_of=gene-X`. rps12's copy
  shares exon 1, as RefSeq annotates it. In a mitogenome only a duplicate
  of the whole gene counts (Daucus ccmFc and nad4 on its second contig).
- Unit tests run on GitHub Actions (Python 3.10 and 3.12) on every push.
- `CITATION.cff`.

## 0.3.3

`poa run` is 4 to 10 times faster (tRNAscan-SE with `--mid`, and origins
moved before tRNAscan-SE runs). Genes both organelles have are checked
for the other organelle's DNA, and two new options, off by default, look
for the rest of it: `--cross-search` (the other organelle's gene models)
and `--cross-align` (BLAST+, plastid against mitogenome). psbF's profiles
start at its Met in every lineage. gfatk 0.7.0 for linearize's resolve
tier, with its version recorded on the contigs it promotes; it is on
GitHub but not yet on bioconda or crates.io, so until then install it with
`./install.sh` or its release binary.

- gfatk 0.7.0 (`environment.yml`, the recipe, `install.sh`; on GitHub,
  with a Linux release binary, but not yet on crates.io or bioconda). Its
  `resolve` reads depth from trimmed path coordinates and all well-aligned
  reads. On the 54 dataset graphs that went through linearize's resolve
  tier, 43 circuits pass the promotion gate against 25 with 0.6.3; the
  released binary gives byte-identical output to the build that was
  measured on. Circuit headers gain `repeat_runs=`,
  `unspanned_repeat_runs=` and `unspanned_at=` before `path=`; every
  linearize step parses them (tests/test_linearize_headers.py).
  `_resolve_one.sh` now records the gfatk version beside each resolve
  FASTA, `05_promote_resolve.py` writes it into the promoted contig's
  header (`gfatk_version=`), and the GFF's region feature carries it
  (`resolver_version=`).
- `poa run` is 4 to 10 times faster: Arabidopsis 6 minutes -> 1, Daucus
  11 -> 1.5, Vitis 19 -> 2 (2 cores, with `--cross-search
  --cross-align`). The GFFs are identical apart from tRNAscan-SE's weakest
  hits, below.
  - tRNAscan-SE runs behind its `--mid` filter: 1-2 s per genome instead
    of 85-325 s, which was most of a run. It missed only hits of 25 bits
    or less on three test genomes. In the GFFs, the Daucus and Vitis
    mitogenomes come out identical, and Arabidopsis' mitogenome loses a
    trnT-UGU only tRNAscan-SE called (15.4 bits; RefSeq's Arabidopsis
    mitogenome has no trnT). Plastid trnA-UGC keeps its oatkDB model,
    without tRNAscan-SE's partial hit stretching exon 1 to 105 bp (now 58;
    the exon is about 38). `--trnascan-full` (and `01_run_trnascan.py
    --full`) runs the full search.
  - A gene across a circular contig's origin is looked for in the nhmmscan
    and rRNA calls, before tRNAscan-SE, so tRNAscan-SE runs once, and only
    the organelle whose origin moved is scanned again (before, both
    organelles' whole gene calling ran twice: Vitis' tRNAscan-SE alone took
    518 + 501 s). A tRNA only tRNAscan-SE calls across an origin still
    moves it, as before. The origins chosen and the GFFs are the same as
    with the old order.
- GFF: a gene both organelles have (rpl2, rpl16, rps3, rps4, rps12, rps14,
  rps19) whose protein fits the other organelle's references at least
  twice as well as its own is marked as that organelle's DNA:
  `plastid_derived=true` on a mito gene, `mito_derived=true` on a plastid
  one (`common/organelle_origin.py`: a local alignment of the protein to
  both organelles' profiles of the gene). A native copy scores 0.02 to
  0.37 as well against the other organelle's profile, at the median per
  gene. Over the DToL dataset: 148 mito calls in 131 species are plastid
  DNA in the mitogenome - rpl2 84 (mostly grasses and Apiaceae, each
  reported as an incomplete mito rpl2), rps14 25, rpl16 18, rps12 12,
  rps19 5, rps4 4 - and no plastid call is mito DNA. Without the options
  below, only these seven genes can show it: gene calling searches each
  organelle's contigs with its own organelle's gene models.
- `poa run --cross-search` and `--cross-align`, both off by default, look
  for the other organelle's DNA in each genome
  (`denovo_annotation/transfers.py`, also `05_organelle_transfers.py` for
  a whole dataset). The findings go into `tables/organelle_transfers.tsv`
  and into the GFFs as `biological_region` features.
  - `--cross-search` searches each organelle's contigs with the other
    organelle's oatkDB models too, and keeps a hit that beats every own
    model on its stretch by 10 bits or more: `plastid_derived=true` in a
    mitogenome, `mito_derived=true` in a plastome.
  - `--cross-align` (both organelles; needs BLAST+, now in the recipe and
    `environment.yml`) aligns the plastid to the mitogenome
    (`blastn -task dc-megablast`; at least 100 bp at 80% identity or more)
    and marks the stretches they share in both GFFs (`shared_with`,
    `other_region`). It doesn't say which way the DNA moved. minimap2
    (asm20) held 81 of the 143 plastid genes `--cross-search` found in
    five mitogenomes; BLAST held 132.
  - Results: *Vitis vinifera*'s mitogenome has 82 plastid genes or pieces
    and 60.5 kb shared with its plastome, *Daucus carota*'s 39 and 47.9 kb,
    and carrot's plastome has a cox1 piece in both inverted-repeat copies.
    The searches take 15 to 31 seconds of a run.
  - If poa moves an origin, both sides are mapped back. Everything else in
    the GFFs is unchanged by the options.
- psbF has an angiosperm profile of its own, from RNA-edited proteins of 86
  DToL angiosperms started at the Met (39 columns). The old one (56
  columns, 12 before the Met and a 7-residue insertion) started psbF 11
  codons early in grasses and sedges: of 1,064 DToL angiosperm psbF, 203
  now start 11 codons later and 1,061 align end to end (none did); on 13
  RefSeq plastomes psbF starts within 3 bp 11 -> 13, plastid starts 613
  -> 615 of 671, none lost. The fern, horsetail and clubmoss psbF
  profiles had the same fault in small (three columns before the Met,
  from calls that began early): their references now start at the Met
  too (42 -> 39 columns; the other plastid profiles are unchanged).
- The fern, horsetail and clubmoss plastid held-out figures, measured
  again with orfedit 0.2.1, transsplice 0.3.3 and the trimmed psbF
  profiles (README). Fern: aligned to 99% or more 589 of 614 (596 as
  first built; 578 before the psbF trim), horsetail 455 of 500 (446),
  clubmoss 80 of 87 (78). Fern RNA edits found / calls
  right 81% / 81% single-exon and 77% / 83% spliced, 49 genes reading
  through a stop the RNA never edits (36): since the stop rules more fern
  plastid genes read a stop through by the U-to-C edit ferns make at
  stops (issue #1).

## 0.3.2

atp6 starts at the first ATG of its open reading frame, and spliced genes
are read round a circular contig's origin and whole from one copy of a
repeat. Needs orfedit 0.2.1 and transsplice 0.3.3 (`environment.yml`,
`install.sh`): with orfedit 0.2.0 poa warns and starts atp6 where its
profile aligns, and with transsplice 0.3.2 spliced genes are as in 0.3.1.

- atp6 starts at the first ATG of its open reading frame (orfedit 0.2.1,
  `--upstream-start atp6`, on the default angiosperm references; with an
  older orfedit poa warns and starts it where its profile aligns, as
  before). Its presequence, 18 to 146 codons before the conserved part,
  is too variable to align; RefSeq annotates it from the frame's first
  ATG. A gene starting at an ACG (an edit away from AUG) keeps that
  start. On 19 RefSeq angiosperm mitogenomes: atp6 starts within 3 bp 8
  -> 14 of 19, single-exon mito starts 401 -> 407 of 457, none made
  wrong (both ends 390 -> 393; on PMGA's ten genomes, starts 200 -> 206).
  Over 1,785 atp6 copies in 836 DToL angiosperm mitogenomes, 861 start
  further upstream, median 87 codons; nothing else about them changes.
  The rule applies in the runs on the default references only: ferns,
  horsetails and liverworts, which correct atp6 on profiles of their own,
  do not get it.
- Spliced genes round a circular contig's origin, and genes taken whole
  from one copy of a repeat (transsplice 0.3.3). An exon can now cross
  the origin itself: fern plastid ndhB, whose exon 2 beside exon 1 does,
  came from the other copy of the inverted repeat, trans, in 6 species;
  now cis in all. An exon that had been cut off at the origin is read
  whole (54 proteins score higher, median by 149: mito ccmFc, nad1, nad2
  and nad4 of mosses and liverworts among them). And where exons came
  from two copies of a mitochondrial repeat and one copy holds the whole
  gene, the gene is now taken from that copy (Dryopteris nad2 and nad7,
  Huperzia nad5, Equisetum cox1). Over the dataset: junctions the
  references have cis that came out trans within one contig 162 -> 133;
  complete genes unchanged (21,616 of 22,160); planted-indel recall and
  held-out exon placement unchanged. Of the 139 genes with such a
  junction under 0.3.2, 98 have no whole cis copy in their assembly at
  all: what remains (mito nad4, nad2, nad7, ccmFc, rpl2) is mostly the
  assembly's own arrangement. A gene across the origin is written with
  its end past the contig's length, as before. The frameshift table has
  transsplice's new `near_end` column (always false: poa gives
  transsplice no end margin, which still costs plastid recall, 707 ->
  691 of 894, applied to the chosen gene only).
- The plastid gene-end figures (README, `reports/pmga_comparison`) now
  count *Pinus thunbergii*, which the harness had scored as having no
  calls: poa had moved its plastome's origin, and the harness read the
  calls on poa's rotated working copy. poa's own GFF was right. Starts
  within 3 bp on 13 RefSeq plastomes: 564 -> 613 of 671 (was 528 -> 574
  of 626 without it); the stop figures were measured on the other 12.
- *Liriodendron* sdh4, whose edit-made stop the 0.3.0 stop rule missed,
  ends right with the references rebuilt from 111 species (the profile
  now ends at that stop): the README no longer lists it as open.

## 0.3.1

Spliced-gene calls change where a gene was joined across loci that the
references join cis. Needs transsplice 0.3.2 (`environment.yml`,
`install.sh`).

- Spliced genes no longer joined across loci where the references join
  them cis (transsplice 0.3.2, `--trans-junction-penalty`). Each template
  now has a `junctions.tsv` giving, per junction, in how many RefSeq
  references it is cis and in how many trans (`write_junction_counts`;
  `00_build_exon_profiles.py --junctions-only` rewrites them), and poa
  passes `--trans-junction-penalty 60`
  (`reconstruct.DEFAULT_TRANS_JUNCTION_PENALTY`): a junction that comes
  out trans costs 60 times its share of references cis, weighed only when
  transsplice looks beside a neighbour for an exon apart, or leaves one
  out. Two causes are fixed: a gene in diverged copies joined from two or
  three of them (plastid clpP without introns in Cyperaceae and
  *Aquilegia*, two intronless copies 16 kb apart), and a short exon taken
  from a chance match far away (the 8-codon exon 3 of plastid rps12 in 87
  species, most of which have lost its intron: IRLC legumes, *Hypericum*,
  horsetails, liverworts). Over the dataset's 22,160 reconstructed genes:
  junctions the references have cis that came out trans within one contig
  332 -> 162 (plastid rps12 exon 2 to 3: 87 -> 0, clpP 52 -> 8; mito rps3
  24 -> 6); junctions the references have trans unchanged (5,034); no gene
  has more junctions apart; 195 proteins changed, 194 to a lower
  whole-gene score (median 15.6 lower, at most 61), one higher; 6 genes
  fewer complete, where a far exon was left out. Exon placement held out
  on 24 RefSeq genomes unchanged (523 of 578 exons); planted 1-bp indels
  in spliced genes found 691 -> 707 of 894 (plastid), 692 -> 697 of 768
  (mito). Needs transsplice 0.3.2; with an older one poa warns and runs
  without the penalty. Still apart: mostly
  mito nad4, nad2, nad7, ccmFc and rpl2, with strong exons both sides
  (issue #1).

## 0.3.0

Annotations change throughout. This release adds the liverwort, fern,
horsetail and lycophyte lineages, which `--lineage auto` finds. It reads
the angiosperm references from the RNA-edited proteins of 111 species, and
records editing sites per profile column. Genes now start and end at
codons, and exons are no longer joined across two copies of a repeat. It
needs orfedit 0.2.0 and transsplice 0.3.0, and `poa check` says when they
are older; use transsplice 0.3.1, the version that stops the joins across
repeat copies. On the ten RefSeq mitogenomes of the PMGA comparison
(`reports/pmga_comparison.pdf`), poa places both ends of 273 of 333 coding
sequences within 3 bp of the annotation (PMGA 269), and of 200 of the 245
single-exon ones (PMGA 200). Known gaps are listed in
https://github.com/Euphrasiologist/poa/issues/1.

- The bioconda recipe is named `plant-organelle-annotator`, because the
  name `poa` there belongs to the POA v2 aligner. The command is still `poa`.
- gfatk 0.6.3 (environment.yml, install.sh, recipe). `poa run` only uses
  `gfatk stats`, which is unchanged. In `linearize`, `gfatk resolve` no
  longer writes each link's overlap twice, gives the same circuit every
  time it is run, and follows the reads through repeats. install.sh builds
  it from the GitHub tag because crates.io does not have 0.6.3 yet.
- Licence declared as `MIT AND GPL-3.0-only` (pyproject, recipe). The code
  is MIT; three of the four rRNA models in `data/rrna/plant.hmm` are
  barrnap's, which is GPL-3.0 (see `data/rrna/NOTICE`).

- Spliced genes no longer joined from two copies of a repeat
  (transsplice 0.3.1), and the GFF says which junctions are
  trans-spliced. transsplice took either of two identical copies of an
  exon, so in hundreds of plastomes ndhB and rpl2 were joined across the
  two copies of the inverted repeat: exons 60-90 kb apart on opposite
  strands, which a reader of the GFF could only take for trans-splicing.
  Now an exon on a junction that is not cis is looked for next to its
  neighbours, and round the origin of a circular contig, and taken from
  there if the gene scores no lower. Over the dataset's 22,160
  reconstructed genes: ndhB with a trans junction in 426 species -> 8,
  plastid rpl2 329 -> 0, rps12's exon 2 to 3 cis in 386 -> 1,238 of
  1,326, cox2 142 -> 20, nad7 63 -> 21; 125 proteins changed, each to a
  higher score; no gene scores lower; planted indels found as before.
  In the GFF a reconstructed gene's mRNA lists its junctions
  (`junctions=cis,trans,...`, or `other_contig`), and a gene with any
  that is not cis has `exception=trans-splicing`; a cis gene across a
  circular contig's origin is written with its end past the length, and
  its unitig coordinates come from the placements one lap on. A
  trans-spliced gene `poa run` annotated with the origin moved keeps its
  exons where they are (rps12's first exon was written past the contig's
  end in 19 of 153 runs).
- Where a single-exon gene starts (orfedit 0.2.0, `--start-search`).
  The alignment starts a gene wherever the profile's first columns
  match, not always at a start codon. A gene whose first aligned codon
  is not ATG (or ACG, an edit away from AUG) now starts at the nearest
  ATG within 10 codons (`scan.DEFAULT_START_SEARCH`) - upstream in an
  open frame, or downstream at a column whose references can start with
  Met - else the nearest ACG. With the same profiles, on 19 RefSeq
  mitogenomes and 13 RefSeq plastomes: starts within 3 bp of the
  annotation 384 -> 401 of 457 (mito) and 528 -> 574 of 626 (plastid),
  one made wrong. On the ten RefSeq mitogenomes of the PMGA comparison
  as built: single-exon coding sequences with both ends placed 189 ->
  200 of 245, all coding sequences 262 -> 273 of 333 (PMGA 200 and
  269). Edit calls unchanged.
- Where a gene ends (orfedit 0.2.0, transsplice 0.3.0; `poa check` says
  when they are too old). A reading frame ends at its first stop codon,
  but the aligner treated a stop as one more codon it could leave out,
  so a gene that ended a few residues before its profile was read on
  over its stop to match the profile's last columns. Now:
  - a stop codon cannot lie in an insertion; with no stop right after
    the aligned protein, the first within 50 codons ends the gene
    (`scan.DEFAULT_STOP_SEARCH`; it was 10, and only when the alignment
    reached the profile's end);
  - a stop the protein goes on matching beyond (a pseudogene, a stop
    the lineage edits away, an error) is aligned to a profile column at
    a cost of 20 (`DEFAULT_INTERNAL_STOP_PENALTY`) and reported: `*` in
    the protein, an `n_internal_stops` column in
    `edited_gene_calls.tsv` and `reconstructed_genes.tsv`, and
    `n_internal_stops` on the mRNA in the GFF. Without it such genes
    (sdh4, rps14) became two frame changes round the stop;
  - a gene is not read through a frame change or an internal stop with
    fewer than 25 profile columns before or after it
    (`DEFAULT_END_MARGIN`): it starts after it, or ends before it in
    its own frame at its own stop. The frame change is still reported,
    with `near_end` true in `frameshifts.tsv` and on its GFF feature
    (single-exon genes; spliced genes get no margin, which cost them
    recall);
  - a gene that runs out of the window it is looked for in is looked
    for again in a longer one. oatkDB's rbcL model is the gene's first
    698 bp, and 300 bp beyond its hit the window ended at codon 341:
    rbcL is now whole, and so are the cemA, ccmFn, rpoC2 and matK calls
    that ended at the window's edge (338 of 16,975 calls did).
  With the same profiles before and after, on 19 RefSeq mitogenomes and
  13 RefSeq plastomes: single-exon genes ending within 3 bp of the
  annotated stop 397 -> 443 of 457 (mito) and 558 -> 621 of 626
  (plastid); frame changes called in those mito genes 23 -> 3; one end
  that was right made wrong (Liriodendron sdh4, a stop made by an edit a
  codon past the profile's end). On the ten RefSeq mitogenomes of the
  PMGA comparison, genus held out: coding sequences with every exon
  placed 238 -> 262 of 333 (single-exon 165 -> 189 of 245), allowing
  for the choice of start codon and the stop 282 -> 294. On 153 DToL
  assemblies: single-exon genes ending at a stop 10,728 -> 11,479 of
  11,608, frame changes genes are read through 234 -> 184 (and 105
  near a gene's end reported, not followed), spliced genes complete
  3,179 -> 3,187 of 3,252, 81 single-exon and 25 spliced genes with an
  internal stop; every lineage call as before. Planted 1-bp indels found
  as before: single-exon 94.7% -> 94.9% of 1,500, spliced mito 90.2% ->
  90.2% of 768, plastid 77.0% -> 77.3% of 894 (`build/recall`). Genes aligned over at least 99% of their profile fall
  where a profile's tail is longer than the species' gene (it used to be
  reached by the step over the stop): ccmC in all 28 mosses, and 71 of
  1,323 mito genes in 64 angiosperms.
- References read again from gene models made with these rules. The
  RNA-derived angiosperm references now come from 111 species (three
  more had finished mapping), and rbcL has a profile of its own (475
  columns; only psbF keeps the old one). The plastid profiles of fern,
  horsetail and clubmoss had been built from the same cut-off calls
  (rbcL 341 columns; fern matK 243 of about 500, rpoC2; clubmoss rpoB)
  and are rebuilt from genes called on the default profiles
  (`build/rnaedit/pilot/tree_seedp.sh`: a lineage's own short profile
  cannot be the seed for its replacement); horsetail gains a clpP
  template and all 72 of its spliced plastid genes are now complete
  (63).
- Angiosperm references rebuilt from RNA-edited proteins. The mito exon
  templates and editing profiles came from 11 RefSeq mitogenomes, mostly
  annotated with the genome's own translation, so at a conserved editing
  site the profile held the unedited residue and there was nothing to
  correct towards: poa found 6% of the edits annotated in RefSeq
  mitogenomes and 2% of those in RNA-seq. They are now built from the 14
  RefSeq angiosperm mitogenomes annotated with edited proteins (a gene a
  record gives unedited is left out, `refseq_mito.unedited`) and from
  genes of 111 DToL angiosperms with the editing their own public RNA-seq
  shows applied (`dev/rna_editome/rna_refs.py`;
  `editing/reference/lineages/angiosperm/README.md` lists the species
  and runs; reads that are not the assembly's plant are recognised by
  the U-to-C differences they show, which no angiosperm edits). The
  plastid templates and editing profiles are built the same way, from
  the RNA-derived genes alone (54 of the 56 plastid genes; rbcL and psbF
  keep the profiles they had). A gene whose
  loci differ in their introns (cox2) gets slots for the full set
  (`exon_profiles.union_exons`). Profiles for rps19, sdh3 and sdh4 are
  new.
- Editing sites. The angiosperm profiles record, per column, whether the
  reference proteins are edited there (a 21st column, `edit`; a site
  needs two genera, `pssm.EDIT_SITE_MIN_GROUPS`). A species that edits
  where the references do is corrected with a C-to-U edit costing 1.5 at
  a known column and 10 at any other (`lineage.KNOWN_EDIT_PENALTY`,
  `NOVEL_EDIT_PENALTY`), in place of 2.5 everywhere. Whether it does is
  read from its own genes: it is first corrected at 2.5 everywhere, and
  takes the two costs if at least 65% of its mitochondrial C-to-U calls
  fall at known columns (10% of its plastid ones, for a plastid alone;
  `lineage.follows_sites`). Of 89 angiosperms 85 do (median 95% of calls
  at known columns; four sedges, with 58 to 62%, keep the one cost).
  Ginkgo, a yew, a hornwort, a spikemoss and a quillwort, which use the
  same references and edit heavily elsewhere, do not (42%, 38%, 32%,
  25%, 25%) and are annotated at the one cost.
  `lineage.tsv` has the counts and an `edit_sites` column.
  On 109 DToL angiosperms with RNA-seq, each annotated without its own
  genus in the references, from the first step (the 14 RefSeq genomes)
  to now: mito single-exon C-to-U sites found 56% -> 77% with 94% -> 97%
  of calls in the RNA; spliced 69% -> 80%, 95% -> 98%; plastid
  single-exon genes aligned end to end 3,426 -> 4,044 of 4,561, with 8%
  -> 93% of edit calls in the RNA (259 -> 1,520 right calls), spliced 12%
  -> 95%. On 19 RefSeq mitogenomes, genus held out, from poa as it was:
  coding sequences with every exon placed 424 -> 536 of 655, annotated
  edits found 6% -> 89% with 56% -> 87% of calls right. On 64 DToL
  angiosperms as built: mito single-exon genes aligned end to end 1,196
  -> 1,182, mito edits called 3,271 -> 24,936, plastid single-exon genes
  aligned 2,304 -> 3,016 of 3,577, plastid edits called 3,305 -> 2,263.
  (All with the gene starts and ends of the entries above; a gene now
  started at a start codon gives up the profile columns before it, so
  fewer are aligned end to end than with those alone.)
- Profile scores: pseudocounts are shared out in proportion to the
  background (`pssm.PSEUDOCOUNT_MASS`), not one flat count per residue. A
  residue a protein hardly uses (Cys, Trp in a small ribosomal protein)
  had a background far below its pseudocount and scored +5 to +9 bits in
  every column, which invited edits to it: Arg to Cys at all three
  arginine codons of plastid rps19 in 44 of 46 angiosperms. Every bundled
  lineage profile is rebuilt (the horsetail and lycophyte ones, which
  already shared their pseudocounts out, come out byte for byte the
  same); held out on 8 mosses, plastid calls at the ordinary cost go from
  314 to 199 with the same number right.
- Moss and liverwort have plastid profiles of their own for petB, petD
  and rpl16 (56 genes, from 53), built from the second exon of the RefSeq
  genes. Without them every moss took the same Ala-to-Val "edit" in petD
  from the angiosperm profile. Plastid edits called in 28 mosses: 91 ->
  42; in 64 liverworts: 3,679 -> 3,211.
- `poa check` says when orfedit or transsplice is too old.
- Needs orfedit 0.2.0 and transsplice 0.3.0 with `--known-edit-penalty`
  and `--novel-edit-penalty`; an older one cannot read the profiles with
  editing sites, and poa stops with a message saying so.
- `--lineage liverwort`, chosen by `--lineage auto`: exon templates for 17
  genes and editing profiles for 22, from 27 RefSeq liverwort mitogenomes.
  Liverwort genes have introns angiosperm ones lack (atp1, atp9, cob,
  cox1, cox3, nad3, nad4L, rps14) and none of the trans-splicing; nad7, a
  pseudogene in nearly all liverworts, is not reconstructed. With each
  genome's genus held out, on the 27 genomes against their annotation:
  1,542 of 1,696 annotated exons placed within 3 bp (176 on the
  angiosperm references), 305 of 337 intron-containing genes with every
  exon placed (0), 17 annotated genes with a frameshift call (144), none
  not called (126). On 64 DToL liverworts: spliced genes complete 1,072
  of 1,082 (372 of 635), frameshift calls 20 (590), and 12 mito edits
  called in the nine complex thalloids, which do not edit (942). The
  references are unedited RefSeq proteins, so editing in leafy liverworts
  is found in part only (README).
- Plastid references for moss, liverwort, horsetail and lycophyte, as
  fern has: exon templates and editing profiles used for the plastid
  genes of the species that take the lineage. Moss and liverwort ones are
  built from 26 and 30 RefSeq plastomes (`fetch_references --organelle
  pltd`, `00b_build_lineage_profiles.py --organelle pltd --fetch`),
  horsetail and lycophyte ones from RNA-edited genes of DToL assemblies.
  Plastid single-exon genes aligned end to end, against RNA-seq:
  horsetail 263 of 431 -> 439 of 445 with 713 -> 59 edits called (the
  RNA shows a handful), clubmoss 57 of 89 -> 76 of 79, moss 405 of 626
  -> 597 of 624, leafy liverwort 230 of 358 -> 333 of 358 with calls
  right 37% -> 53%.
- Moss genes are aligned at an edit cost of 6, not 2.5
  (`lineage.EDIT_PENALTY`), on the moss profiles and templates of both
  organelles. Against RNA-seq of 16 DToL mosses, edits called in plastid
  single-exon genes go from 579 (127 in the RNA) to 31 (16). The few
  mosses that do edit their plastids lose most of their calls.
- `--lineage auto` now finds liverworts, ferns, horsetails and
  clubmosses as well as mosses. Each lineage's mito profiles are compared
  with the angiosperm ones gene by gene, and a species takes the lineage
  that wins by the most per gene if that reaches the lineage's margin
  (215 for moss, 275 for liverwort, 60 for fern, 250 for horsetail and
  lycophyte, calibrated against the angiosperm profiles as rebuilt
  above). Ferns, horsetails and clubmosses, which keep the angiosperm
  references, are then annotated as with `--lineage` forced.
  `lineage.tsv` now has one `<lineage>_margin` column per lineage in
  place of `angiosperm_score` and `moss_score`. On fresh runs of 153
  assemblies every call is right: 64 of 64 liverworts, 30 of 30 ferns,
  28 of 28 mosses, 9 of 9 horsetails, 4 of 4 clubmosses, with 12
  angiosperms, 3 gymnosperms, a hornwort, *Isoetes* and *Selaginella*
  left on the angiosperm references. Of 716 angiosperms scored from the
  dataset's stored gene calls, the highest reaches 50 on the liverwort
  profiles, 28 on the moss ones and 12 on the fern ones.
- Needs transsplice 0.3.0 for one thing more: where a species has lost
  introns, several exon slots sit end to end in one genomic exon, and
  earlier builds filled two of them at most (liverwort cox1 was
  incomplete in 28 of 64 species; 23 of those are complete with it).
- `--lineage horsetail`, for *Equisetum*: exon templates for 11 genes and
  editing profiles for 23, from gene models built on RNA-seq of eight
  Darwin Tree of Life *Equisetum* species (no horsetail mitogenome is
  annotated in GenBank; `trans_splicing/reference/lineages/horsetail/
  raw_rna/README.md`). C-to-U editing only.
  With each species' own loci left out in turn, on nine assemblies:
  single-exon genes aligned end to end 172 of 189 (119 of 218 on the
  default references), spliced genes complete 86 of 86 (64 of 80), genes
  with a frameshift call 4 (45), RNA edits found 80% with 96% of calls
  right (44% / 50%), and all 110 exon junctions with intron-spanning
  reads as the reads show. A template or profile may come from one
  species (`exon_profiles.LINEAGE_MIN_LOCI`), with 0.25 pseudo-
  observations a column (`LINEAGE_PSEUDOCOUNT`).
- `--lineage lycophyte`, for clubmosses (Lycopodiaceae): exon templates
  for 15 genes and editing profiles for 19, with stop codons read through
  as for fern. The four RefSeq clubmoss mitogenomes give the exon
  structures but unedited proteins (templates from them found a fifth of
  the edits RNA-seq shows), so the references are the RefSeq annotations
  of *Phylloglossum drummondii* and *Lycopodium japonicum* with the
  editing their own RNA-seq shows applied, plus loci of three Darwin Tree of Life clubmosses
  (`trans_splicing/reference/lineages/lycophyte/README.md`). Three RefSeq
  genomes with their genus held out: 176 of 198 annotated exons placed
  within 3 bp (51 on the default references), 41 of 44 spliced genes with
  every exon placed (4), 3 genes with a frameshift call (14). Three
  dataset clubmosses, own loci held out, against RNA-seq: 88 of 98 edits
  found with 88 of 100 calls right (65 of 119, 65 of 147).
- Genes with introns in one lineage only are reconstructed from that
  lineage's exon templates and left out of its single-exon editing
  (`reference_genes.LINEAGE_EXTRA_SPLICED`, `mito_spliced()`): fern atp1,
  cox1 and rps14, horsetail cox1, lycophyte atp6, atp9, cob, cox1, cox3,
  nad3 and rps14. Fern, held out by genus on eleven ferns: atp1 complete
  in 11 of 11 and cox1 in 9 of 11 (no single-exon call of either aligned
  end to end), rps14 without the frameshift call it drew in every copy,
  and 77-91% of their RNA edits found against 34-49%.
- `--lineage fern`: plastid genes are corrected against fern plastid
  references (`reference_genes.LINEAGE_PLASTID`; 614 RNA-edited proteins
  of 56 single-exon genes and 94 spliced-gene loci from the eleven
  RNA-seq ferns), with stop read-through only. Held out by genus:
  single-exon genes aligned end to end 596 of 614 (339), RNA edits found
  82% with 83% of calls right (74% / 59%), spliced genes 81% / 83% (65% /
  50%), genes running past a never-edited stop codon 36 (81).
  `00b_build_lineage_profiles.py` and `00_build_exon_profiles.py` take
  `--organelle pltd` with `--lineage fern`.
- Output for species on the angiosperm and moss references is unchanged.

- `--lineage fern`: transsplice may slide an exon junction up to 6 bases
  where the whole-gene alignment gains (`lineage.JUNCTION_SLIDE`, its new
  `--junction-slide`; skipped with a warning on a transsplice without
  it). Against intron-spanning RNA reads in 11 ferns, 135 of 144
  junctions then give the transcript the reads show, against 126 - nad5's
  22 bp exon 3 was a base or two off in all ten. Fern only: held out on
  the angiosperm RefSeq genomes it moves two plastid exons off.
- Fern single-exon RNA proteins now cover all eleven RNA-seq ferns (183
  proteins; the nine ferns whose assemblies had been replaced were
  annotated again), and the editing profiles are rebuilt from them. On
  all 29 DToL ferns' 562 single-exon copies this changes little: 492
  aligned over 99% as before, frameshift calls 14 -> 11; planted 1-bp
  indels found in 81 of 87. rps2, rps11, sdh3 and sdh4, which only the
  non-Polypodiales ferns have, align end to end in 27 of 29 copies.
- Fern references rebuilt from RNA-seq editomes of eleven Darwin Tree of
  Life ferns (nine Polypodiales, Azolla filiculoides): each species'
  RNA-seq mapped to its own assembly, the editing it shows applied to the
  genes poa calls, bundled as `trans_splicing/reference/lineages/fern/
  raw_rna/` (79 spliced-gene loci) and `editing/reference/lineages/fern/
  rna_proteins.fasta` (148 single-exon proteins), each with a README of
  species, runs and method. With `--lineage fern`:
  - the six GenBank ferns whose proteins only have stops edited out are
    left out of the exon templates (`LINEAGE_UNEDITED_MITOGENOMES`);
  - editing profiles use 2 pseudo-observations per column shared out by
    composition, as the exon slots do (`LINEAGE_PSEUDOCOUNT`), and
    template columns under half the references have are dropped
    (`exon_profiles.LINEAGE_GAP_THRESHOLD`);
  - other U-to-C edits are called at a cost of 5 on fern profiles and
    templates (`lineage.REVERSE_EDIT_PENALTY`; orfedit and transsplice
    `--reverse-edit-penalty`), not on plastid genes or genes on borrowed
    profiles.
  Held out by genus against the RNA: single-exon genes 80% of C-to-U
  edits found with 96% of calls right (42% and 92% on the previous fern
  profiles, 46% and 70% on the angiosperm ones) and 88% / 97% for U-to-C;
  spliced genes 82% / 97% and 92% / 96% (9% / 74% and 50% / 93% before).
  On 18 DToL ferns that supplied no RNA: spliced genes aligned over 99%
  74 -> 137 of 159, genes with a frameshift call 29 -> 7. Spliced genes
  running past a never-edited stop codon 52 -> 13 of 89. The whole-gene
  column mask is now empty. Exon junctions agree with intron-spanning
  reads at 116 of 144, as before.
  The single-exon figures in the two entries below counted nine ferns
  whose assemblies had been replaced after their gene calls were made;
  without them the previous fern profiles align 329 of 397 copies over
  99% (the new ones 351) and the angiosperm ones 202.
- `--lineage fern`, for ferns, quillworts and hornworts (never picked by
  `auto`): the angiosperm references, with orfedit and transsplice
  allowed to read a genomic in-frame stop codon as Gln or Arg by a
  U-to-C RNA edit, at the cost of a C-to-U edit (`common/lineage.py`,
  `STOP_EDIT_PENALTY`; needs orfedit and transsplice builds with
  `--stop-edit-penalty`, and stops with an error otherwise). These
  lineages edit both ways - a Polypodiales mito gene has about nine such
  stops - and without it each one cost a skipped column, a frameshift
  call or an early gene end. On 30 DToL fern assemblies: single-exon
  mito copies aligned over 99% of their profile 152 -> 292 of 702,
  frameshift calls 277 -> 113; spliced mito genes aligned over 99%
  0 -> 80 of 249, plastid 74 -> 117 of 233; U-to-C comes to 32% of mito
  and 6% of plastid edits, against 33-35% and 1-10% measured in fern
  transcriptomes. Edit tables gain an `edit` column (`C>U`/`U>C`) and the
  GFF's `sequence_alteration` features say `edited_from=T;edited_to=C`
  for the reverse ones. In a dataset run, species recorded as fern in
  `lineage.tsv` go through transsplice as a batch of their own.
- Fern editing profiles (`editing/reference/lineages/fern/mito/`, 22
  single-exon mito genes), used with `--lineage fern` in place of the
  angiosperm ones: from the five ferns whose deposited proteins carry
  their RNA-seq editome (`FERN_EDITED_MITOGENOMES`: Haplopteris
  ensiformis and the per-gene records of Azolla rubra, A. pinnata,
  Marsilea mutica and Salvinia molesta), one protein per species and
  gene (`lineage_profiles.one_per_species`). On 538 single-exon mito
  copies in 29 DToL ferns, against the angiosperm profiles with stop
  read-through: aligned over 99% of the profile 231 -> 412, frameshift
  calls 46 -> 44, planted 1-bp indels found 43% -> 61%, C-to-U calls per
  copy 11.0 -> 7.3. Cross-validated on the five species' own editomes
  (each held out): 29-41% of real C-to-U edits found with 60-94% of
  calls right, against 47-60% and 49-71% on the angiosperm profiles;
  stop read-throughs found 85-100% on both. matR and nad9 are left on
  the angiosperm profiles. `column_mask.py --editing` can mask editing
  profile columns the dataset's ferns lack; none reached the 80%
  threshold, so `profile_mask.tsv` is empty.
- Fern exon templates (`trans_splicing/reference/lineages/fern/`), used
  for spliced mito genes with `--lineage fern`: from seven annotated
  leptosporangiate fern mitogenomes (`FERN_MITOGENOMES`: three
  Woodwardia, Blechnopsis, Dryopteris, Osmunda, and Haplopteris's nine
  chromosomes; none RefSeq, and Dryopteris drops out because its
  annotation does not match its sequence). nad1, nad4, nad5 and nad7 have
  four exons, nad2 five, rps3 three, cox2 and rpl2 two, rps10 one; no
  ccmFc; every intron cis. Reference proteins are checked against their
  genomes allowing U-to-C as well as C-to-U edits (78 of 91 loci pass),
  and slot profiles are cut from the annotated, edited proteins, since a
  fern exon's own translation has stop codons in it. Whole-gene profile
  columns that at least 80% of the DToL fern reconstructions leave
  unaligned are dropped (`whole_gene_mask.tsv`, `column_mask.py`;
  `00_build_exon_profiles.py --no-mask` builds without): 94 columns over
  seven genes, most in nad5 and nad2. On 29 DToL fern assemblies, against
  the angiosperm templates with stop read-through on: complete spliced
  mito genes 149 -> 231 of 248 (rpl2 0 -> 28, rps10 1 -> 29, rps3
  0 -> 26), genes aligned over 99% of their profile 80 -> 109 (62 before
  masking); planted 1-bp indels found 74% (77% on the angiosperm
  templates, different planted sets). nad7 still aligns end to end in
  only 8 of 29 (27 on the angiosperm template): its first 22 columns come
  from the Woodwardia and Blechnopsis annotations and fall just short of
  the masking rule. Horsetails and lycophytes do worse on these templates
  and stay on the default. Single-exon genes still use the angiosperm
  editing profiles.
- Planted-indel recall, re-measured after the exon-placement and
  reverse-editing work (`build/recall`, 54 gfatk assemblies left out):
  mito spliced genes 88.2% -> 88.0% of 768 with other calls in the same
  genes 143 -> 75; plastid spliced 74.5% -> 77.2% of 894; single-exon
  93.3% of 1,500, unchanged. With `--lineage fern` (stop read-through off
  -> on, angiosperm templates): fern mito spliced 45% -> 77%, fern mito
  single-exon 39% -> 46%.
- Exon placement in spliced genes, and gene ends. Checked on the 24
  RefSeq genomes the exon templates come from, each with its own genome
  held out of the templates, 89% of 477 exons now have both ends within
  3 bp of GenBank's (65% before; base-exact 68% against 45%), 15 of 16
  exons of 30 bp or less (none before), 142 of 169 last exons end exactly
  at the stop codon (73) and 166 of 178 first exons start exactly at the
  start codon (120). Three changes:
  - Exon-slot profiles (`00_build_exon_profiles.py`) score against the
    whole protein's composition with 2 pseudo-observations per column
    (`--slot-pseudocount`, now the default; `none` for the old way), and
    lose end columns on their intron side that most references lack
    (one reference annotating an intron boundary 7 codons out put every
    other species' ccmFc exon 2 that far into its intron). The old slot
    profiles were inverted for short exons - a residue the exon lacks
    scored as a match in every column. All shipped slot profiles and
    floors (mito, moss, plastid) are rebuilt; `--slots-only` rebuilds
    them without touching `whole_gene.pssm`.
  - transsplice (0.3.0, unreleased): every short exon slot gets a
    whole-contig search and a search beside its neighbouring exons, and
    the whole-gene alignment plus intron-end motifs choose between what
    they find and what filled the slot; the first exon is cut back to
    the start codon and the last ends at the stop codon.
  - orfedit (0.2.0, unreleased; `--stop-search`, default 10 codons): a
    corrected single-exon gene whose profile stops short of the protein's
    end is extended to the stop codon. On the same 24 genomes 89% of
    plastid and 80% of mito edited genes end exactly at GenBank's stop
    (17% and 67% before); 511 ends fixed, none made wrong.
  The whole-gene profiles of nad1, nad2, nad5 and rps3 are back to the
  RefSeq-only ones: the versions refined from DToL reconstructions
  (`02_bootstrap_refine.py`) had learned nad5's misplaced exon 3, and
  with them the whole-gene alignment preferred the wrong exon (like a
  reference exon in 569 of 972 DToL assemblies, against 880 with the
  RefSeq profile; none before). Their `whole_gene_score`s are lower for
  it (nad5 median 2,607 -> 1,663). Refine again only from reconstructions
  made with this version.
  Slot floors are 0.075 of the lowest reference self-score
  (`FLOOR_FRACTION`; half before): the new profiles are sharper, and at
  half, ferns and lycophytes, which run on the angiosperm templates, lost
  most of their exons (117 complete mito genes in 29 assemblies fell to
  27). Lower was better at every value tried down to 0.075, with held-out
  placement unchanged; the cost is a few more short exons placed that
  resemble no reference exon.
  On the DToL assemblies (transsplice alone, angiosperm templates,
  the 54 assemblies re-resolved with gfatk 0.6.3 left out):
  complete mito genes 5,957 -> 7,423 of 8,566 (cox2 +401, nad4 +302,
  ccmFc +275, rps3 +238, nad1 +205, rpl2 +113; rps10 -94, in angiosperms
  placements unlike any reference exon, in ferns because their rps10 has
  one exon), plastid 9,373 -> 9,868 of 9,954 (rps12 +303, clpP +105,
  rps16 +41); nad5 exon 3 like a reference exon in 861 of 927 (0 of 775),
  nad1 exon 4 928 of 928 (79 of 834), plastid rps12 exon 3 973 of 1,139
  (0 of 837), rps16 exon 1 812 of 852 (2 of 777). Genes with a frameshift
  call: mito 1,521 -> 762 (ccmFc 568 -> 268, nad1 215 -> 12, rpl2 292 ->
  171, cox2 118 -> 5; nad7 37 -> 65), plastid 362 -> 74 (rps12 136 -> 0,
  rps16 106 -> 23). On the 174 moss assemblies with the moss templates:
  1,555 of 1,566 genes complete (1,550), 24 with a frameshift call (165).
  `frameshifts_dtol.tsv`'s reconstruction
  rows are rebuilt from these runs. On Arabidopsis (smoke test): nad1
  0.936 -> 0.997 identical to RefSeq, nad5 0.990 -> 0.997, cox2 and rpl2
  reconstructed (were raw), plastid rps16 0.85 -> 0.99, rps12 0.94 ->
  1.00.
- Frameshifts: every protein-coding gene poa corrects is aligned allowing
  a change of reading frame, and each change is reported - single-exon
  genes through orfedit >= 0.2.0 (`tables/frameshifts.tsv`), spliced ones
  through transsplice >= 0.3.0 (`tables/reconstructed_frameshifts.tsv`,
  naming the exon) - with the skipped bases' coordinates, 1- or 2-base
  type, a `window` the change could equally well sit in (a homopolymer
  run, say), and `dtol_assemblies`, how many DToL assemblies have one at
  the same place in the same gene (`editing/reference/frameshifts_dtol.tsv`,
  built without the 54 assemblies resolved by gfatk before 0.6.3). Also a
  `frameshift` child of the gene's CDS in the GFF, and
  `n_frameshifts`/`n_new_frameshifts`/`frameshifted_genes` in the QC
  table, printed at the end of `poa run`. Frame-change penalty 20, no
  filters. On 1-bp indels planted in the coding sequence of real DToL
  genes: single-exon genes 92% found (96% plastid, 88% mito), 99% with the
  right type, and genes without a frameshift corrected exactly as with
  frame changes off; mito spliced genes 84% (652 of 778); plastid spliced
  genes 92% when the indel is in the copy reconstructed. Known weak
  point, in the README: calls in spliced genes are common and mostly
  recurrent (9% of DToL mito reconstructions; ccmFc 29%). With older orfedit/transsplice
  there are no frameshift calls (a warning says so);
  `--frameshift-penalty inf` turns them off.
- transsplice 0.3.0 aligns the joined exons in frame 0 only, which changes
  results with frame changes off too: on the 8,993 DToL mito spliced
  genes 528 differ from 0.2.1, nearly all nad5, 174 of which become
  complete and none stop being complete.
- `00_build_exon_profiles.py` takes `--exclude ACC`, `--out-dir` and
  `--slot-pseudocount` (see the exon-placement entry above).
- Plastid spliced genes (atpF, clpP, ndhA, ndhB, rpl2, rpoC1, rps12, rps16,
  ycf3) are reconstructed by transsplice like the mito ones, from exon
  templates built from 13 RefSeq plastomes across land plants
  (`trans_splicing/reference/plastid/`; `00a_fetch_references.py
  --organelle pltd`, `00_build_exon_profiles.py --organelle pltd`), and
  replace the raw multi-exon models in the plastid GFF when complete (73%
  of DToL plastid rps12, 87-100% for the rest). On Arabidopsis, all nine come
  out identical or nearly identical (0.99-1.00) to RefSeq.
  One copy per gene is reconstructed, so the second inverted-repeat copy
  of ndhB, rpl2 and rps12 isn't checked for frameshifts separately (in a
  graph assembly both copies come from one unitig).
- Circular contigs: a gene running through the start of a circular contig
  (an oatk contig not marked `circular=false`, or a finished, linearised
  organelle FASTA) was called as two partial genes, one at each end.
  `poa run` now moves such a contig's origin into its longest gene-free
  stretch, calls genes again, and maps the GFF and tables back onto the
  input, the gene as one feature ending past the contig's length (GFF3's
  convention for `Is_circular=true` sequences). With a GFA the contig is
  left as it is, with a warning, as unitig coordinates need the
  assembler's origin.
- `poa run` ends with single-sample QC: a `pass`/`flag`/`fail` line per
  organelle, with reasons, in `<name>.qc.tsv`. It applies the dataset QC
  gate's rules (dead ends, fragmentation, circularity, unjoined contigs,
  core genes, genome size against the genus, mito/plastid
  cross-alignment), with the dataset-derived parts - the core-gene set and
  per-genus genome sizes from the DToL assemblies - shipped as reference
  data (`qc_basic_stats/reference/`). Re-run over all 2,906 DToL
  assemblies, it gives the dataset gate's status and reason strings for
  every assembly that has files, apart from two where the dataset gate is
  wrong: a stale graph-stats row (Silene vulgaris mito) and an assembly
  with no core genes recorded as unknown rather than 0% (Neottia ovata
  mito). `--genus` sets the genus for the size check (default: the first
  word of `--name`). Checks that need a GFA (gfatk) or both organelles
  (minimap2) are listed as not assessed when they can't run.
- RNA editing correction now covers 26 single-exon mito genes, up from 7.
  Genes the dataset-built profiles don't cover (they need a gene to be
  single-copy in 80% of species) use bundled profiles built from the 11
  angiosperm RefSeq mitogenomes (`editing/reference/profiles_refseq/`).
  On Arabidopsis, with Arabidopsis held out of the profiles, the median
  protein identity of the 19 newly corrected genes against RefSeq rises
  from 0.837 to 1.000 (rps12 0.57 -> 1.00, atp9 0.51 -> 1.00). The 7
  existing profiles, the plastid annotation and the moss lineage call are
  unchanged.
- gfatk 0.6.2 (environment.yml, install.sh, recipe). `poa run` only uses
  `gfatk stats`, which is unchanged; 0.6.2 fixes `gfatk resolve` walking
  junctions the graph has no link for. `linearize/06_reannotate_promoted.py`
  reads each circuit's walk from its contig header (`path=`, gfatk >= 0.6),
  falling back to the resolve log for older outputs.
- `00b_build_lineage_profiles.py` takes `--lineage angiosperm`, and
  `--exclude ACC` / `--out-dir` for held-out validation.
- Editing correction covers every substantial mito copy of a gene, not just
  the best-scoring hit: any other hit covering at least half the HMM that
  isn't another gene's stronger locus, kept if orfedit aligns at least 80%
  of the profile. Arabidopsis's second atp6 (a different protein, 349 aa)
  goes from raw (0.785 identity to RefSeq) to edited (0.975). Across the
  DToL gene calls this is up to 1,366 extra mito copies (atp1 163, atp9
  107). Plastids still correct the best hit only.
  `edited_gene_calls.tsv` and `predicted_edits.tsv` gain `contig`,
  `hit_start` and `hit_end` columns naming the copy.
- Split ccmFn: where mitochondrial ccmFn is two genes (Brassicaceae,
  Allium, Galeopsis - 37 species in the DToL dataset), its two nhmmscan
  hits are named ccmFn1 and ccmFn2, as in RefSeq, and each is corrected
  against its own profile, built from 11 RefSeq Brassicaceae and Allium
  mitogenomes. Before, gff_export could chain the pieces into one
  cis-spliced ccmFn when they were close, and editing corrected the first
  piece against the full-length gene (Arabidopsis ccmFN1 1380 bp vs
  RefSeq's 1149). With Arabidopsis held out, ccmFN1 goes from 0.826 to
  0.995 identity and ccmFN2 from 0.784 (raw) to 1.000.
- The Arabidopsis smoke check keeps every RefSeq copy of a gene (atp6 x2,
  ccmFN1/ccmFN2) and pairs copies with GFF models one-to-one; before, the
  second RefSeq atp6 overwrote the first.

## 0.2.0

Annotations are unchanged from 0.1.0. On the full dataset each reworked
stage gave the same output as before (trans_splicing's tables up to row
order and ties between equal-scoring repeat copies), and `poa run`'s GFFs
are byte-identical. The changes are in how poa is built and called.

- Every stage `poa run` uses is now an importable module, and `poa run`
  calls them as functions in a single process instead of running each stage
  script as a subprocess. Each function takes its paths as arguments and
  raises `StageError` on failure. The `src/NN_*.py` stage scripts are now
  thin wrappers with the same flags as before.
- `poa.run.run()` takes keyword arguments
  (`run(mito="x.fasta", outdir="out", lineage="moss")`), so a sample can be
  annotated from Python.
- The command line uses click. Bad options (a missing input file, an
  unknown `--lineage`, `-t 0`, no `-o`) are usage errors with exit status 2,
  reported before anything runs, and `-h` works as well as `--help`.
- Pipeline modules report through `logging`, in the same `[info]`,
  `[warn]` and `[err]` format as before.
- New dependency: click >= 8.
- Code formatted with black (line length 120); tests clean up the
  temporary directories they create.

## 0.1.0

First release.
