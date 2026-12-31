# Reference lineages

poa's first references were angiosperm ones, and other land plants differ
in both things they encode: where the introns are, and how much the
transcripts are edited. On the angiosperm references only 12% of moss
spliced genes came out complete, and 98% of moss mito calls were
"corrected" towards the angiosperm protein. poa therefore picks a
reference lineage per species (`--lineage auto`, the default; any lineage
can be forced):

| lineage | for | mito references | plastid references |
|---|---|---|---|
| angiosperm | seed plants, and anything not recognised | 14 RefSeq mitogenomes annotated with edited proteins, and RNA-edited genes of DToL angiosperms | RNA-edited genes of DToL angiosperms |
| moss | mosses | 20 RefSeq mitogenomes | 26 RefSeq plastomes |
| liverwort | liverworts | 27 RefSeq mitogenomes | 30 RefSeq plastomes |
| fern | ferns | RNA-edited genes of 11 DToL ferns, on top of angiosperm | the same 11 ferns |
| horsetail | *Equisetum* | RNA-edited genes of 8 DToL horsetails, on top of angiosperm | the same horsetails |
| lycophyte | clubmosses | RNA-edited genes of two RefSeq and three DToL clubmosses, on top of angiosperm | two DToL clubmosses |

The editing stage aligns the species' mito genes to the angiosperm
profiles and to each other lineage's (plain C-to-U editing), and the
species takes the lineage whose profiles beat the angiosperm ones by the
most per gene, provided that reaches the lineage's margin over at least
4 genes (215 for moss, 275 for liverwort, 60 for fern, 250 for horsetail
and lycophyte; `common/lineage.py` has the calibration). Anything less
clear stays angiosperm. Moss and liverwort replace the angiosperm
references outright; fern, horsetail and lycophyte keep them and add
exon templates and editing profiles of their own, and are looked for
among the species still on the angiosperm references. The call and the
margins are written to `tables/lineage.tsv`
(`analysis/editing/results/lineage.tsv` stage by stage), and the editing
and trans_splicing stages use it. The lineage is read from the
mitochondrial genes: a plastid run on its own uses the angiosperm
references unless `--lineage` names one.

On fresh runs of 153 Darwin Tree of Life assemblies every call was
right: 64 of 64 liverworts, 30 of 30 ferns, 28 of 28 mosses, 9 of 9
horsetails and 4 of 4 clubmosses, with 12 angiosperms, 3 gymnosperms, a
hornwort, *Isoetes* and *Selaginella* left on the angiosperm references.
The ferns furthest from the fern references, *Ophioglossum* and
*Cryptogramma*, have margins of 87 and 140. On the dataset's stored gene
calls the highest of 716 angiosperms reaches 50 on the liverwort
profiles, 28 on the moss ones and 12 on the fern ones. Output for a species is the same whether its lineage
is detected or forced (15 species compared).

Angiosperm. An editing profile corrects a gene towards its reference
proteins, so those have to be the edited ones. The first angiosperm
references were RefSeq proteins, most of them the genome's own
translation, and poa found one annotated edit in twenty. They are now
the proteins of the 14 RefSeq mitogenomes that are annotated edited, and
genes of DToL angiosperms with the editing their own public RNA-seq
shows applied; the plastid ones are RNA-derived throughout. Those
proteins also say where editing happens, and each profile records the
columns edited in at least two genera. A C-to-U edit then costs 1.5 at
such a column and 10 anywhere else, where a difference from the profile
is far more often a residue of the species' own; without that, most
edits called in fast-evolving plastid genes (rpoC2, matK) were wrong.

The two costs suit a plant that edits where angiosperms do. Gymnosperms,
hornworts, quillworts and spikemosses use the same references and edit
heavily elsewhere, so each species is first corrected at one cost (2.5)
everywhere, and takes the two only if at least 65% of the C-to-U edits
then called in its mitochondrial genes are at known columns (10% of the
plastid ones, when there is no mitochondrion to judge by). Of 89
angiosperms 85 do, with a median of 95% there; four sedges, whose
mitochondrial genes have drifted furthest, have 58 to 62% and keep the
one cost. Ginkgo has 42%, a yew 38%, a hornwort 32%, a spikemoss 25%
and a quillwort 25%, and these too are annotated at the one cost. `tables/lineage.tsv` gives the counts and the outcome
(`edit_sites`).

With each species' genus left out of the references, against the RNA-seq
of 109 DToL angiosperms and the annotation of 19 RefSeq mitogenomes:

| | RefSeq edited proteins alone | with the RNA-derived genes | and editing sites |
|---|---|---|---|
| mito single-exon genes: C-to-U sites in the RNA found | 56% | 71% | 77% |
| ... edit calls that are in the RNA | 94% | 93% | 97% |
| mito spliced genes: sites found | 69% | 78% | 80% |
| ... edit calls that are in the RNA | 95% | 96% | 98% |
| plastid single-exon genes aligned end to end (of 4,561) | 3,426 | 4,044 | 4,044 |
| ... sites found, 32 species whose reads are the assembly's own | 14% | 70% | 75% |
| ... edit calls that are in the RNA | 8% (259 right) | 40% (1,474) | 93% (1,520) |
| plastid spliced genes: edit calls that are in the RNA | 12% (64 right) | 59% (729) | 94% (835) |
| RefSeq coding sequences with every exon placed (of 655) | 505 | 535 | 536 |
| RefSeq annotated edits found | 68% | 84% | 89% |
| ... edit calls that are annotated | 85% | 86% | 87% |

Before any of this, with references of unedited proteins and genes not
yet ended at their stops, poa placed 424 of the 655 RefSeq coding
sequences and found 6% of their annotated edits.
A silent edit changes no residue and cannot be called, and the RNA-seq is
mostly poly-A selected, so "found" is out of a list that holds
unprocessed transcripts' partial edits. It is also often another
plant's than the assembly, and where the two differ by a C/T the reads
show an edit that is not one: hence the plastid row for the 32 species
without such differences (over all 109, the same calls are 42% of the
"sites"). Checked site by site against the reads, 93% of the mito calls
with at least 10 reads are edited there and another 3% in under a fifth
of the reads; of the plastid ones, 90% and 4%.

atp6. Its annotated starts lie 18 to 146 codons before the conserved
part, which its profile begins at: a presequence too variable to align,
annotated from the first ATG of the open reading frame. With orfedit
0.2.1 poa starts angiosperm-reference atp6 there (`--upstream-start
atp6`, scan.UPSTREAM_START_GENES), unless the gene starts at an ACG an
edit makes into AUG. On 19 RefSeq angiosperm mitogenomes atp6 starts
within 3 bp of the annotation went from 8 to 14 of 19, single-exon mito
starts from 401 to 407 of 457, none made wrong; four of the five atp6
still wrong now start further upstream than RefSeq does. Over 1,785 atp6
copies in 836 DToL angiosperm mitogenomes 861 start further upstream
(median 87 codons); their alignment, edits, frame changes and ends are
as before.

Still open: starts RefSeq's own records disagree on. Of the single-exon
genes of ten RefSeq mitogenomes, 200 of 245 had both ends within 3 bp of
the annotation (164 before the start and stop rules above; the atp6 rule
adds 3 in the gene-end harness); most of the rest are rps4, mttB, rpl16
and matR, whose annotated starts differ from record to record. A
plastid-derived rpl2 in a mitogenome is reported as an incomplete mito
rpl2 where it used to pass for a complete one.

Moss. Moss mitochondria have their own intron set (nad1 has 3 exons, not
5; nad2 2; nad4 2) and edit little. On the 956-species dataset, all 174
mosses were called moss and no other species was, and moss spliced genes
went from 12% to 99% complete. Moss genes are aligned at an edit cost of
6, not 2.5 (`lineage.EDIT_PENALTY`): against RNA-seq of 16 DToL mosses,
poa at 2.5 called 579 edits in 626 plastid genes and 127 of them were in
the RNA; at 6, on the moss plastid references, it calls 31 and 16 are.
That gives up the real edits of the few mosses that do edit their
plastids (*Brachythecium rutabulum* and *Fissidens dubius*, about 80
sites each, of which 10 to 15 are still found), for proteins that are
otherwise the genome's own.

Liverwort. Liverwort mitochondrial genes are split differently again
(cob 4 exons, cox1 up to 10, cox2 and cox3 3, atp1 3 or 1; none
trans-spliced) and the complex thalloids do not edit at all. With each
genome's genus left out of the references, on 27 RefSeq liverwort
mitogenomes against their own annotation:

| | angiosperm references | liverwort references |
|---|---|---|
| annotated exons placed within 3 bp | 176 of 1,696 | 1,542 of 1,696 |
| intron-containing genes with every exon placed | 0 of 337 | 305 of 337 |
| single-exon genes placed | 172 of 697 | 579 of 697 |
| annotated genes with a frameshift call | 144 | 17 |
| annotated genes not called | 126 | 0 |
| spliced genes complete, 64 DToL liverworts | 372 of 635 | 1,072 of 1,082 |
| frameshift calls, same | 590 | 20 |
| mito edits called in 9 complex thalloid liverworts | 942 | 12 |

Most single-exon genes still off are ccmB, ccmFn and nad6, whose
annotated start differs between the RefSeq records themselves. nad7, a
pseudogene in nearly all liverworts, is not reconstructed, and rpl6 and
rps8, which liverworts keep, have no gene model and are not called. The
references are the RefSeq proteins, which are unedited, so in the leafy
and simple thalloid liverworts, which do edit, poa finds part of the
editing only: against RNA-seq of 14 DToL species, 226 edits called in
132 mito genes and 142 of them right, of 581 in the RNA (on the
angiosperm references, 594 called in the 122 genes placed and 124
right, of 406).

Plastids. Each lineage but angiosperm has plastid exon templates and
editing profiles of its own, used for the species that take the lineage.
Against the angiosperm-built profiles poa "edited" these plastids
towards the angiosperm protein - 713 edits called in 431 plastid genes
of 8 horsetails, whose RNA shows a handful.

| plastid single-exon genes, against RNA-seq | aligned end to end | edits called | of them in the RNA |
|---|---|---|---|
| horsetail, 8 species (each left out in turn) | 263 of 431 -> 439 of 445 | 713 -> 59 | 6 -> 9 |
| clubmoss, 2 species (each left out in turn) | 57 of 89 -> 76 of 79 | 401 -> 282 | 214 -> 186 |
| moss, 16 species | 405 of 626 -> 597 of 624 | 579 -> 31 | 127 -> 16 |
| leafy liverwort, 15 species | 230 of 358 -> 333 of 358 | 541 -> 286 | 198 -> 153 |
| complex thalloid liverwort, 4 species | 119 of 178 -> 167 of 178 | 112 -> 36 | 1 -> 1 |

The moss and liverwort rows are not held out (their references are
RefSeq plastomes of other individuals, often of the same genus). See
`trans_splicing/README.md`, `editing/README.md` and the READMEs under
`reference/lineages/`.

`--lineage fern` is for ferns, and, forced, for quillworts (*Isoetes*)
and hornworts, which are not detected. These lineages edit U to C as well as C to
U, and their organelle genes have genomic in-frame stop codons that
editing turns into Gln or Arg - about nine per mitochondrial gene in
Polypodiales. Without the lineage set, treat a fern's proteins and
frameshift calls as unreliable: each unread stop is a skipped column, an
apparent frame change or an early end. Horsetails and clubmosses have
lineages of their own (further down); *Selaginella* has none and belongs
on the default.

With it, orfedit and transsplice read such stops through at the cost of a
C-to-U edit, and mitochondrial genes are corrected against fern
references: exon templates for the spliced genes (nad1, nad4, nad5 and
nad7 have four exons in ferns, rps3 three, rps10 one, and there is no
ccmFc; atp1, cox1 and rps14, which have no intron in angiosperms, have
one in ferns and are reconstructed from templates too) and editing
profiles for 22 single-exon genes. On those fern references other U-to-C
edits are called too, at a cost of 5; plastid genes, which have fern
references of their own, and the mitochondrial genes still on angiosperm
profiles (matR and nad9 among them) get stop read-through only. It needs
builds of orfedit
and transsplice with `--stop-edit-penalty` and `--reverse-edit-penalty`.
U-to-C edits are marked `U>C` in the `edit` column of the edit tables and
`edited_from=T;edited_to=C` in the GFF.

The fern references are built from edited proteins only. Few ferns have a
deposited mitochondrial editome (*Haplopteris ensiformis* and four
Salviniales; Kwok van der Giezen et al. 2025), so most come from eleven
Darwin Tree of Life ferns - nine Polypodiales in six genera, *Azolla
filiculoides* - whose own RNA-seq was mapped to their assemblies and the
editing it shows applied to their genes (`lineages/fern/raw_rna/` and
`editing/reference/lineages/fern/rna_proteins.fasta`; each has a README
with the species, runs and method). The six GenBank ferns whose proteins
only have their stop codons edited out are not used for profiles: with
them in the exon templates, transsplice found 9% of the C-to-U edits the
RNA shows.

Scored against that RNA, with each genus held out of the references in
turn (found = share of the RNA's edits called, right = share of calls
the RNA confirms; an RNA edit is one in at least 20% of reads):

| | C-to-U found / right | U-to-C found / right |
|---|---|---|
| single-exon genes, angiosperm profiles | 46% / 70% | 45% / 89% |
| single-exon genes, fern profiles | 80% / 96% | 89% / 97% |
| spliced genes, fern templates | 82% / 97% | 92% / 96% |

On the 18 DToL ferns that supplied no RNA, spliced mitochondrial genes
aligned over 99% of their template go from 74 to 137 of 159 against the
previous fern templates, and genes with a frameshift call from 29 to 7;
they get as many edit calls per gene as the eleven that did. Planted 1-bp
indels are found in 82% of spliced genes and in all 60 planted single-exon
ones. Exon junctions were checked against the RNA too: of 144 with
intron-spanning reads, 135 give the transcript the reads show, with
transsplice allowed to slide a junction a few bases (`--junction-slide`,
which the fern lineage sets where transsplice has it; 126 without). The
other nine are off by a base or two - nad2's first junction in eight
species, where the alternatives give nearly the same protein and neither
has a recognisable intron end. Two of 89 spliced genes run past a stop
codon that is never edited. Nine of the 29 ferns had their assemblies
replaced after their genes were first called; all figures here are from
calls on the current ones.

atp1, cox1 and rps14 were single-exon calls across an intron until they
got exon templates, from gene models built on the same RNA (the introns
are the junctions intron-spanning reads show). Held out by genus on the
eleven ferns, atp1 is complete in 11 of 11 (none of 19 single-exon calls
aligned end to end, and 6 drew a frameshift call), cox1 in 9 of 11 (0 of
12), and rps14 no longer draws the frameshift call it drew in all 12
copies; of the RNA edits in the three genes 84%, 77% and 91% are found,
with 95% or more of the calls right, against 49%, 39% and 34%.

Fern plastid genes are corrected against fern plastid references as
well, from the same eleven ferns: 613 edited proteins of 56 single-exon
genes and 79 loci of the 9 spliced ones
(`trans_splicing/reference/lineages/fern/plastid/`). Held out by genus,
against the land-plant plastid references every other lineage uses (as
first built, before rbcL and matK were read whole):

| | land-plant references | fern plastid references |
|---|---|---|
| single-exon genes aligned end to end | 339 of 614 | 596 of 614 |
| RNA edits found / calls right, single-exon | 74% / 59% | 82% / 83% |
| RNA edits found / calls right, spliced | 65% / 50% | 81% / 83% |
| genes running past a stop codon the RNA never edits | 81 | 36 |

Measured again the same way with poa 0.3.2's tools (orfedit 0.2.1,
transsplice 0.3.3) and the psbF profiles trimmed to their Met
(`build/rnaedit/pilot/remeasure033nb.sh`): single-exon genes aligned to
99% or more 589 of 614, RNA edits found / calls right 81% / 81%
(single-exon) and 77% / 83% (spliced), and 49 genes running past a stop
codon the RNA never edits. They had the gene's own stop read through, as
Gln by the U-to-C edit ferns make at stops or as a stop inside the gene,
to match profile columns the references have beyond this species' end,
and ran 2 to 35 codons to the next stop. None of the stop edits 0-30
columns from a plastid profile's end was in the RNA, so with orfedit 0.2.2
and transsplice 0.3.4 poa reads no plastid stop through in a profile's
last 30 columns (mitochondrial genes do edit stops that close to the end:
15 of 18 in the last 10 columns). Fern psbJ ends at a stop made by a C-to-U
edit, CGA read as UGA, in all five genera, and poa now ends it there. With
both, 49 genes fall to 4, edits found and calls right are unchanged, and 11
genes that now end at their own stop count as aligned below 99% (577 of
614), being shorter than their references. Held out the same way, horsetail
plastid genes align to 99% or more in 455 of 500 (9 species; the RNA
shows almost no plastid editing) and clubmoss ones in 80 of 87 (2
species, RNA edits found / calls right 79% / 60%).

Plastid calls are less often right than mitochondrial ones: about one in
seven is a C that other fern genera edit, or have as T, and this species
leaves alone. Other U-to-C edits are not called in plastid genes: they
found 91% of the plastid U-to-C sites against 77%, but only 42% of those
calls were in the RNA.

`--lineage horsetail` is for *Equisetum*, the one living genus of
horsetails. No horsetail mitogenome is annotated in GenBank, so its exon
templates (11 genes) and editing profiles (23) come from gene models
built on RNA-seq of eight *Equisetum* species in the Darwin Tree of Life
dataset: the introns are the junctions intron-spanning reads show, and
the proteins carry the C-to-U editing the reads show. Horsetails do not
edit U to C, so the editing model is the default one. *Equisetum* genes
are split differently from angiosperm ones - cox1 has three introns,
nad7 four exons, rps3 three, rps10 no intron, and nad1 five exons that
are not the angiosperm five. Poly-A RNA-seq holds few mitochondrial
reads, and two species (*E. sylvaticum*, *E. telmateia*) supply most of
the references; a profile is built from as little as one species
(`trans_splicing/reference/lineages/horsetail/raw_rna/README.md`).

With each species' own loci left out in turn, on nine *Equisetum*
assemblies (the default-reference figures are for the eight that have
them):

| | default references | horsetail references |
|---|---|---|
| single-exon genes aligned end to end | 119 of 218 | 172 of 189 |
| spliced genes complete | 64 of 80 | 86 of 86 |
| genes with a frameshift call | 45 | 4 |
| RNA edits found / calls right, single-exon | 44% / 50% | 80% / 96% |
| RNA edits found / calls right, spliced | 47% / 58% | 79% / 99% |

All 110 exon junctions with intron-spanning reads agree with the reads.
The four frameshift calls left are in matR, whose *Equisetum* reading
frame is short and differs between species. ccmFn aligns over 89% of its
profile: its HMM hit is in two pieces and the correction window stops
short of the start.

`--lineage lycophyte` is for clubmosses (Lycopodiaceae). Their genes
have an intron set of their own: atp6, atp9, cob, cox1, cox3, nad3 and
rps14 have introns that angiosperms lack, nad2 has three exons, nad4 two,
cox2 four, rps3 three, and the ccm genes and nad7 are gone. A few
in-frame stop codons are edited away, so the lineage reads stops through
as the fern one does. Four clubmoss mitogenomes are in RefSeq, but with
unedited proteins: templates built from them placed exons and found a
fifth of the edits RNA-seq shows. The references are therefore the
RefSeq annotations of *Phylloglossum drummondii* and *Lycopodium
japonicum* with the editing their own RNA-seq shows applied (all 35
genes, 289 C-to-U and 5 U-to-C edits; all 34 genes, 266 C-to-U edits),
plus the genes that poly-A RNA-seq covers in three Darwin Tree
of Life clubmosses
(`trans_splicing/reference/lineages/lycophyte/README.md`).

| | default references | lycophyte references |
|---|---|---|
| annotated exons placed within 3 bp, 3 RefSeq genomes, genus held out | 51 of 198 | 176 of 198 |
| spliced genes with every exon placed | 4 of 44 | 41 of 44 |
| genes with a frameshift call | 14 | 3 |
| spliced genes complete, 3 DToL clubmosses, own loci held out | 15 of 27 | 45 of 45 |
| RNA edits found / calls right, same | 65 of 119 / 65 of 147 | 88 of 98 / 88 of 100 |

All 21 exon junctions that intron-spanning reads cross in the three
dataset clubmosses are as the reads show. The edit figures rest on the
18 genes with enough reads, and the references on two deeply sequenced
species, so treat this lineage as less tested than the fern one. atp9's
third exon, 7 bp, is rarely placed; extra copies of atp4, atp8 and rps2
draw frameshift calls that may well be real; and nad6 draws one near its
end in most clubmosses, where the species' proteins differ in length,
which probably is not. It is not for
*Selaginella* or *Isoetes*, whose mitogenomes are unlike these
(*Isoetes* edits like a fern).
