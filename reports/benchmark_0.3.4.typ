#import "@local/report:0.1.0": *
// every table is read from data/bench034/, and the figures the prose quotes from data/bench034/numbers.typ; both are
// written by build/bench034/make_report_data.py from the benchmark runs; the scripts are recorded in dev/benchmark/ (its README)
#import "data/bench034/numbers.typ": *
#show: report.with(
  title: "poa 0.3.4 against PMGA and PGA",
  subtitle: "Benchmarks of the 28 November 2026 release",
  abstract: [
    PMGA (Li et al. 2025) annotates angiosperm mitogenomes with MAKER against curated
    references and predicts RNA editing with Deepred-mt. poa 0.3.4 and PMGA's published
    container were run on the same 22 angiosperm mitogenomes and scored the same way, with
    each genome's genus kept out of poa's references. On gene models poa is now ahead: every
    exon placed in #held-cds of 333 annotated coding sequences against PMGA's #pmga-cds, with
    the lead in spliced genes (#held-spliced of 88 against #pmga-spliced) and the two level on
    single-exon ones; PMGA still has more ends exact to the base (#pmga-exact against
    #held-exact). On editing, Deepred-mt finds a few more of the edits RefSeq annotates
    (#pmga-found% against #held-found%), while poa's calls are as often right against RefSeq
    and more often right against RNA-seq. poa ran #time-ratio times faster on one core, in a
    sixth of the memory, and in the two genomes tried it finds every plastid-derived gene
    PMGA's second reference set adds. On plastids, against PGA on 53 RefSeq plastomes outside
    poa's references, poa 0.3.4 places every exon in fewer coding sequences (#pp-all against
    #pga2-all), ahead on spliced genes and behind on single-exon gene ends; making petB, petD
    and rpl16 spliced genes, since, takes it to #pp2-all and level allowing for start and stop
    choice. The same held-out tests give poa's figures for plastids, ferns, horsetails and
    clubmosses, exon placement, gene ends and frameshift detection; none of them moved by more
    than a point or two from the tools of the week before, except where this release meant
    them to.
  ],
)

= What was run

Every poa figure here is from the released code: poa 0.3.4 (tag `0.3.4`) with orfedit 0.2.2,
transsplice 0.3.4 and gfatk 0.7.0 built from their release commits. PMGA (Li et al. 2025,
_Plant Communications_ 6:101191) is the figshare container run on 23 November for the first
comparison, on the same 22 angiosperm mitogenomes: ten RefSeq records (_Arabidopsis_,
_Liriodendron_, rice, maize, tobacco, beet, grape, _Brassica napus_, soybean, _Silene
latifolia_) and twelve Darwin Tree of Life assemblies. Its editing calls are Deepred-mt's,
run on PMGA's own intermediate files at its cut-off of 0.9, since the container's driver
never calls that step. PMGA's outputs were scored again with the scorers poa is scored with,
and every PMGA figure came out as it did in the 26 November report, so the two can be read
side by side.

poa is shown two ways. "As shipped" is `poa run --mito FASTA --lineage auto -t 1` on each
genome with the references the package ships. Most of the ten RefSeq genomes, and all five
assemblies with RNA-seq, are among those references, so these figures flatter poa. "Genus
held out" annotates each genome with references rebuilt without its genus: every species of
that genus is taken out, the editing profiles and exon templates of both organelles are
rebuilt from the rest, and poa's editing stage and transsplice, with the options poa 0.3.4
gives them, are run on the genome's gene calls (`build/rnaedit/cv.py`). That harness had
fallen behind the package in two ways, the trans-junction cost of 0.3.2 and the second,
in-frame pass for rpl2 of 0.3.4, and was brought up to it first. The held-out figures are
the ones to compare. PMGA could not be held out the same way, and most of the RefSeq genomes
are probably among those its references and Deepred-mt were built from.

= Speed and memory

Both tools ran on one core of the same farm, mitochondrion only (@tab-time). poa took a
median of #poa-median-s s a genome against PMGA's #pmga-median-min min, about #time-ratio
times faster, and the largest genome, a 1.45 Mb _Carex_ assembly in four contigs, took
#largest-poa-s s against #largest-pmga-min min. poa's peak memory was #poa-max-gb GB to
PMGA's #pmga-gb. Most of poa's time is nhmmscan's search for genes (tRNAscan-SE, which
took most of a run before 0.3.3, now takes a second or two), most of PMGA's MAKER.

#figure(
  tsv-table(read("data/bench034/timing.tsv")),
  caption: [Wall-clock time and peak memory per genome, one core, mitochondrion only; poa
  with tRNAscan-SE in its default (`--mid`) mode.],
) <tab-time>

= Gene models against the RefSeq annotation

Each annotated coding sequence of the canonical mitochondrial genes (333 across the ten
genomes) is matched to the tool's best model of that gene. An exon counts as placed when
both its ends are within 3 bp of the annotated ones.

#figure(
  tsv-table(read("data/bench034/structure.tsv")),
  caption: [Gene models of ten RefSeq angiosperm mitogenomes against their annotation. "24
  November" is the held-out run behind the 26 November report, scored again here.],
) <tab-structure>

With its genus held out, poa places every exon of #held-cds coding sequences and PMGA
#pmga-cds (@tab-structure). The two agree on most of them: 255 are placed by both and 43 by
neither. Of the 21 that only poa places, nine are spliced (rps10 four times, nad1 and rps3
twice each) and four are mttB; the 14 that only PMGA places are one each of 14 genes. On
single-exon genes the two are level at #held-single of 245; on spliced ones poa has
#held-spliced of 88 to PMGA's #pmga-spliced. Allowing for the choice of start codon and for
the stop, poa has #held-ss and PMGA #pmga-ss; exact to the base, PMGA has #pmga-exact and poa
#held-exact. What neither places is mostly genes whose annotated start lies far from the
conserved part (atp6) or differs from record to record (rpl16, matR, mttB, rps1), where PMGA
follows the annotation's own conventions because its references are curated from such
annotations.

Since the 26 November report poa has gained three spliced genes here, net. rpl2 of
_Arabidopsis_ and _Brassica napus_ now ends about 40 codons into exon 2, as eudicot rpl2
does and the annotation has it, where it used to be read on through a frame change into the
remnant of the longer monocot gene; that is this release's rpl2 rule. _Liriodendron_ nad1
and rice nad4 are now whole, from transsplice's changes since 24 November. Tobacco nad2 is
the one lost, and only on paper: its first exon is now taken from a copy 1.4 kb from exon 2
rather than the identical copy 200 kb away that the annotation names, which gives the same
transcript and is what the cost on a junction between molecules is meant to do. On all 19 RefSeq
mitogenomes held out the same way, which add nine more genomes poa alone was run on, poa
places every exon of 539 of 655 coding sequences, against 536 then and 543 as shipped
(@tab-refseq19).

#figure(
  tsv-table(read("data/bench034/refseq19.tsv")),
  caption: [poa on 19 RefSeq angiosperm mitogenomes (the ten above and nine more), gene models
  against the annotation and edits against the annotated edited proteins of the twelve
  annotated that way.],
) <tab-refseq19>

= Editing against curated edited proteins

Five of the ten RefSeq records (_Arabidopsis_, rice, beet, _Brassica napus_, _Silene_) are
annotated with RNA-edited proteins. A codon whose annotated residue differs from the genome's
own translation is an edit; a predicted edit is right when it falls in such a codon and
gives that residue.

#figure(
  tsv-table(read("data/bench034/edits.tsv")),
  caption: [Predicted edits against the edits annotated in five RefSeq mitogenomes, codon by
  codon. Calls outside the annotated coding sequences, and silent ones, cannot be judged and
  are left out.],
) <tab-edits>

Deepred-mt, as PMGA runs it, finds #pmga-found% of the annotated edits and #pmga-right% of
its calls are right; poa, held out, finds #held-found% with #held-right% of its calls right
(@tab-edits). These figures are where they were on 26 November: nothing in this release
touches angiosperm editing. The two tools get there differently. Deepred-mt judges each
cytidine from the 40 bases around it, so it can call a silent edit, which poa cannot; poa
calls an edit where it brings the protein closer to its edited reference profile, and costs
it less at a column where the references of at least two genera are edited.

The two also differ in what they hand back. PMGA's proteins are the genome's own
translation: of the 1,246 residues that edits make in the 124 of its proteins the same
length as the annotated ones, none is edited. poa writes the protein with its edits applied,
and its GFF carries each edit.

= Against RNA-seq

For five of the twelve dataset assemblies there is public RNA-seq with mitochondrial reads
(_Filago_, _Levisticum_, _Populus alba_, _Bellardia_, _Nardus_). Neither PMGA nor
Deepred-mt has seen these assemblies; poa's references include all five, which is why the
held-out row is the one to read.

#figure(
  tsv-table(read("data/bench034/rna.tsv")),
  caption: [Gene models and predicted edits of five Darwin Tree of Life angiosperms against
  their RNA-seq. A coding sequence reads cleanly when, with the edits the RNA shows applied,
  it translates without an internal stop. The RNA's edits include silent ones, which poa
  cannot call.],
) <tab-rna>

Against the reads (@tab-rna) PMGA with Deepred-mt finds #rna-pmga-found% of the edits, with
#rna-pmga-right% of its #rna-pmga-calls calls right. poa, with each genus held out, finds
#rna-held-found% with #rna-held-right% of its #rna-held-calls calls right: a few fewer edits
and a quarter as many wrong calls (#rna-held-wrong against #rna-pmga-wrong). On gene models
the two are level here; PMGA predicts two more of the 64 introns the reads show. These
figures are those of 24 November, since nothing in this release changes angiosperm
mitochondrial editing.

= Plastid-derived genes

With its second reference set PMGA also annotates genes the mitogenome carries from the
plastid. poa 0.3.4 can search a mitogenome for plastid genes and a plastome for
mitochondrial ones (`--cross-search`, profile searches of the other organelle's genes), and
align the two genomes for stretches they share (`--cross-align`, BLAST). Both are off by
default, and the genes they find are flagged `plastid_derived=true` in the GFF. Both tools
were run on _Liriodendron_ and _Arabidopsis_, poa with each species' RefSeq plastome
alongside its mitogenome (@tab-transfers).

#figure(
  tsv-table(read("data/bench034/transfers.tsv")),
  caption: [Plastid genes in two RefSeq mitogenomes: those PMGA's dataset 2 adds to its
  dataset 1, and those poa's cross-organelle search finds (a hit on part of a gene counts),
  with the stretches the two genomes share.],
) <tab-transfers>

All #lirio-pmga plastid genes PMGA adds in _Liriodendron_ (#lirio-pmga-genes) are among the
#lirio-poa-prot plastid protein genes poa finds there, and poa's hits on them are nearly
whole (ten of the eleven cover over 95% of the gene); its other 19 are more often in part.
poa also reports the plastid tRNA and rRNA genes, and 33.6 kb shared between the two genomes
in 20 stretches. In _Arabidopsis_, PMGA's second set adds nothing, while poa finds parts of seven
plastid protein genes, a median of a fifth of each, which is what a mitogenome's old
insertions mostly are.

= Plastid genes against PGA

PMGA does not annotate plastids, so poa's plastid gene models were compared with PGA (Qu et
al. 2019, _Plant Methods_ 15:50), a command-line annotator that carries a reference
plastome's annotation over to the target by BLAST. Of the other plastid annotators, GeSeq is
a web server only and CPGAVAS2's own site has lapsed; PGA runs locally. The test set is one
RefSeq angiosperm plastome per order, 53 in all, each from a genus in none of poa's
references and not in the Darwin Tree of Life dataset, so poa as shipped is in effect held
out by genus; they hold 4,469 annotated protein-coding sequences. PGA was run with the
_Amborella trichopoda_ reference it ships, which is how its authors annotated angiosperms,
and again with a RefSeq plastome of another genus in the same family (44 genomes) or order
(7). PGA names its temporary files from a set of characters that includes `$`, which the
shell then expands in PGA's BLAST commands, so about one run in five silently returned an
empty annotation (8 and 12 of the 53); every PGA figure here is from a copy with `$` taken
out of that set and nothing else changed. Scoring is as for the mitochondrial genes, on
each tool's final output (poa's GFF, so both copies of the inverted repeat count).

#figure(
  tsv-table(read("data/bench034/plastid.tsv")),
  caption: [Plastid protein-gene models of 53 RefSeq angiosperm plastomes, one per order and
  none of a genus in poa's references, against their annotation, as in @tab-structure;
  one core each. The second row is poa with petB, petD and rpl16 made spliced genes, after
  this test and not yet released (transsplice 0.3.5).],
) <tab-plastid>

On plastids PGA is ahead of poa 0.3.4 (@tab-plastid): every exon placed in #pga2-all coding
sequences with a close reference and #pga1-all with _Amborella_'s, against poa's #pp-all. The
two agree on most: #p-both are placed by both and #p-neither by neither (@tab-plastid-overlap).
poa leads on spliced genes (#pp-spl of 744 against #pga2-spl and #pga1-spl): PGA never places
the trans-spliced rps12 whole, which poa does in 79 of its 99 copies. PGA leads on
single-exon genes, and the #p-pga-only coding sequences that only it places are of two kinds.
#p-three-pga are petB, petD and rpl16, whose first exon of two or three codons poa 0.3.4 did
not model at all, correcting them as single-exon genes. For #p-rest-ss of the other #p-rest
poa's model is right once the choice of start codon and the stop are allowed for, so they
are differences of convention more than errors, in ycf1, ycf2, rps19, accD, ndhF, rpoC2 and
rpoA, where PGA copies its reference's ends. PGA takes #pga2-time a plastome to poa's
#pp-time, and calls nothing for #pga1-nc (_Amborella_) or #pga2-nc (close reference) coding
sequences, where poa calls every gene.

#figure(
  tsv-table(read("data/bench034/plastid_overlap.tsv")),
  caption: [The same 4,469 coding sequences, by which of poa and PGA (close reference)
  place every exon.],
) <tab-plastid-overlap>

Since this test poa makes petB, petD and rpl16 spliced genes (unreleased; it needs
transsplice 0.3.5). Their exon templates are built from RNA-edited loci of 89 to 94 Darwin
Tree of Life angiosperms, as the other plastid spliced genes' are, and each bounds its
intron to between half the shortest and 1.5 times the longest intron of the 13 RefSeq
plastomes in poa's references. Without the bound, the two-codon first exon
matched as well at any ATG-plus-codon within transsplice's 5 kb search and landed 1.4 to 4.8
kb from exon 2, where the introns are 0.5 to 1.2 kb. With it, the first exon is right in 121
of the 137 genes annotated with two exons, none of which 0.3.4 placed, and nothing else on
the 53 plastomes changes: every exon is placed in #pp2-all coding sequences (#pp2-spl
spliced), level with PGA once start and stop choice is allowed (#pp2-ss against #pga1-ss),
and CDS for CDS PGA alone places #p2-pga-only and poa alone #p2-poa-only
(@tab-plastid-overlap). Held out on the 111 angiosperms with
RNA-seq, the three genes' edits are found as they were (49% of the RNA's sites, 124 of 125
calls right). Of the rest, petB's first exon still goes about 130 bp too far in eight
genomes, and ten rpl16 and eight petD records are annotated without their first exon.

= Beyond angiosperm mitochondria

PMGA annotates angiosperm mitochondria and nothing else, and PGA plastids. The rest is poa
on its own, tested the same ways and with the same tools.

== Angiosperms with RNA-seq, both organelles

The five assemblies above are five of 111 Darwin Tree of Life angiosperms whose public
RNA-seq poa's angiosperm references were built from. Each was annotated with references
rebuilt without its genus, in both organelles, and scored against its own reads
(@tab-heldout). In the mitochondrion poa finds 77% of the C-to-U sites in single-exon genes
and 80% in spliced ones, with 97% and 98% of its calls in the RNA. In the plastid it finds
fewer of them, 42% in single-exon genes, but 75% for the 32 species whose reads are the
assembly's own plant: where the reads come from another plant, every difference between the
two shows as an edit poa has no reason to call. Of poa's plastid calls, 93 to 94% are in the
RNA. The figures are those of 24 November to within ten edits in spliced genes.

#figure(
  tsv-table(read("data/bench034/heldout_angio.tsv")),
  caption: [poa on the Darwin Tree of Life angiosperms with RNA-seq, each annotated with
  references built without its genus, against its reads, over the genes with the RNA
  covering 90% or more of the coding sequence in both runs. "24 November" is the run behind
  the 26 November report.],
) <tab-heldout>

== Ferns, horsetails and clubmosses

Each of these lineages has references of its own, built from the RNA-seq of Darwin Tree of
Life species. Held out the same way, by genus for the eleven ferns and two clubmosses and by
species for the nine horsetails, which are all one genus, and scored against each species'
reads (@tab-lineages):
fern mitochondrial genes have 82 to 84% of their edits found with 97 to 98% of calls right,
plastid ones 77 to 81% with 81 to 84% right. Plastid calls are less often right than
mitochondrial ones because about one in seven is a C that other fern genera edit, or have as
T, and this species leaves alone. This release's change to fern gene ends shows in the last
column: four fern plastid genes run past a stop the RNA never edits, where 49 did with the
tools of 0.3.3. Horsetail mitochondrial genes are as good as fern ones; their plastids are
hardly edited (180 edits in the RNA over 500 genes), and the few edits poa calls there are
mostly wrong. The two clubmosses have few genes covered by RNA, and their figures are rough.

#figure(
  tsv-table(read("data/bench034/lineages.tsv")),
  caption: [poa's lineage references held out against each species' RNA-seq: eleven ferns
  and two clubmosses by genus, nine horsetails (one genus) by species. Genes with the RNA
  covering 90% or more; aligned: over 99% of the reference profile. Found: the share of the
  RNA's edits called; right: the share of calls the RNA confirms. The last column counts
  genes that run past a stop codon the RNA never edits.],
) <tab-lineages>

== Exons and gene ends

Exon placement was tested on 24 RefSeq genomes, eleven mitogenomes and thirteen plastomes,
each with its own sequences left out of the exon templates: 90% of mitochondrial and 92% of
plastid exons are placed within 3 bp of the annotation, the same exons as with the
transsplice of 26 November (@tab-exons). Gene ends of single-exon genes were tested on 19 RefSeq mitogenomes and 13
plastomes with orfedit 0.2.2 and poa's options (@tab-ends): stops are within 3 bp of the
annotation for 441 of 457 called mitochondrial genes and 666 of 671 plastid ones, starts for
407 and 615, the same as with orfedit 0.2.1 (its new options are for fern and clubmoss
plastid genes). Many of the mitochondrial starts that
miss are in genes whose records disagree on where they start (rps4, mttB, rpl16, matR) or
whose annotated start lies far upstream of the conserved part (atp6).

#figure(
  tsv-table(read("data/bench034/exons_loo.tsv")),
  caption: [Exons of spliced genes placed within 3 bp of the annotation, each RefSeq genome's
  own sequences left out of the exon templates.],
) <tab-exons>

#figure(
  tsv-table(read("data/bench034/ends.tsv")),
  caption: [Starts and stops of single-exon genes within 3 bp of the annotation (the stop
  codon in or out), orfedit 0.2.2 with poa 0.3.4's options on the gene calls of 19 RefSeq
  mitogenomes and 13 RefSeq plastomes.],
) <tab-ends>

== Frameshifts

poa reports frame changes, which in an assembly are mostly indel errors. 1-bp indels planted
in real genes of Darwin Tree of Life assemblies are found as often as before this release
(@tab-recall): 94.9% in single-exon genes, 90.8% in mitochondrial spliced genes and 79.1% in
plastid ones. The plastid figure is lower because the test counts an indel only where
transsplice modelled the copy it was planted in, and for ndhB, rps12 and plastid rpl2, in the
inverted repeat, that is often the other copy.

#figure(
  tsv-table(read("data/bench034/recall.tsv")),
  caption: [1-bp indels planted in real genes (the same genes, seeds and references as
  before), found when a frame change is called within 10 bp or with the indel in its window.
  "Before 0.3.4": the last run of the same test, with the tools of 24 November (single-exon)
  and 26 November (spliced).],
) <tab-recall>

= Where that leaves the comparison

On angiosperm mitochondria, held out, poa 0.3.4 now places more complete gene models than
PMGA, with its lead in spliced genes, while PMGA has more ends exact to the base. On editing
Deepred-mt finds a few more of the edits RefSeq annotates and can call silent ones; poa's
calls are as often right against RefSeq and more often right against RNA-seq, and poa gives
the edited protein, which PMGA does not. poa is an order of magnitude faster and lighter,
and in the two genomes tried finds every plastid-derived gene PMGA's second set does.

On plastids PGA is ahead of poa 0.3.4, by #pga2-all against #pp-all coding sequences with
every exon placed. Most of the gap was three genes whose first exon poa did not model; with
them spliced (unreleased) PGA alone places #p2-pga-only coding sequences and poa alone
#p2-poa-only. poa is ahead on spliced genes, where PGA never gets rps12 whole, and behind on
where single-exon genes start and stop, which is largely convention. PGA is more than twice
as fast on a plastome; poa also corrects editing and reports frameshifts, which PGA does
not. Beyond angiosperms PMGA does not run and PGA needs an annotated plastome of the group
to start from, while poa has references of its own for ferns, horsetails, clubmosses, mosses
and liverworts; its held-out figures in the first three are where its other tests put them.

#note(title: "Caveats")[
  Ten RefSeq genomes and five assemblies with RNA are a small test, though poa's held-out
  figures on 19 RefSeq genomes and 111 species with RNA say the same. The RefSeq annotations
  are themselves imperfect: the PMGA paper found 9% of published splice sites wrong, some
  "edited" annotations are predictions, and records disagree on where rps4, mttB, rpl16 and
  matR start. Public RNA-seq is often from another plant than the one assembled, and where
  the two differ the reads show a difference that is not an edit. The held-out harness runs
  poa's editing stage and transsplice on gene calls from earlier poa runs, not `poa run`
  itself. PMGA's supplement was not read, its web server may behave differently from the
  container, and its editing step was run outside the container's own driver. Of the 53
  RefSeq plastomes, 47 do not say how they were annotated; records made by a transfer tool
  like PGA, GeSeq or CPGAVAS2 would favour PGA's conventions for gene ends. Mosses and
  liverworts were not measured again for this release.
]
