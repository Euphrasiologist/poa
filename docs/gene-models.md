# Gene models: frameshifts, exon placement, gene ends

## Frameshifts

Every protein-coding gene poa corrects is aligned to its reference
profile allowing a change of reading frame inside it, and each change is
reported: an assembly indel (e.g. a miscounted homopolymer) or a real
pseudogene, which poa can't tell apart - check it against the reads.
Single-exon genes go through orfedit (>= 0.2.0); spliced genes - mito
nad1/2/4/5/7, ccmFc, cox2, rpl2, rps3, rps10 and plastid atpF, clpP,
ndhA, ndhB, rpl2, rpoC1, rps12, rps16, ycf3, and with transsplice >= 0.3.5
petB, petD and rpl16 - through transsplice (>= 0.3.0), which aligns the
joined exons and names the exon. petB, petD and rpl16 begin with an exon of
two or three codons, which transsplice looks for only within an intron's
length of the next exon (their templates' `introns.tsv`: half the shortest
to 1.5 times the longest intron of the 13 RefSeq plastomes). Where it finds
none, the single-exon correction is written instead, and a lineage with
plastid references of its own (fern, horsetail, clubmoss, moss, liverwort)
keeps them single-exon genes on its own profiles.

Each frameshift is a row of `tables/frameshifts.tsv` (single-exon) or
`tables/reconstructed_frameshifts.tsv` (spliced, with the exon `slot`):
the skipped bases' 0-based `start`/`end`; `n_bases` (1 = one base too
many for the frame, e.g. a 1-bp insertion; 2 = one too few, e.g. a 1-bp
deletion); `window_start`/`window_end`, the stretch the change could
equally well sit in (a homopolymer run, say); and `dtol_assemblies`, how
many DToL assemblies have one at the same place in that gene. It is also
a `frameshift` feature under the gene's CDS in the GFF (`window=` when
wider than the skipped bases), and counted in the QC table
(`n_frameshifts`, `n_new_frameshifts` - seen in at most 2 DToL
assemblies - and `frameshifted_genes`; not part of the status). `poa run`
prints them:

```
[poa] frameshifts mito: 2, 0 not seen in DToL - rps14 (in 12 DToL), rps19 (in 4 DToL) -> tables/frameshifts.tsv
```

(Arabidopsis's mitochondrial rps14 and rps19 are pseudogenes.) A
frameshift seen in many DToL assemblies is a feature of the gene; one
seen nowhere else in a gene that otherwise aligns well is the first thing
to check.

How well it works, on 1-bp indels planted at random in the coding
sequence of real DToL genes (scripts in `build/fs_val`, `build/ts_val`):
single-exon genes 92% found (96% plastid, 88% mito; 94% in genes' best,
near-complete copies), 99% with the right type, the indel at the call or
inside its window. Spliced genes: mito 84% found (652 of 778; rpl2, rps10
and cox2 are the weak ones), plastid 92% when the indel is in the copy
reconstructed (74% overall, as the second inverted-repeat copy of ndhB,
rpl2 and rps12 isn't reconstructed), 99-100% with the right type and all
in the right exon (the spliced-gene figures were measured before the
exon-placement changes below and not repeated since). The misses are mostly short genes (rps19, atp9, rps14)
and indels near a gene end, with too little gene on one side to tell.
Across the DToL assemblies there's a mean of 2 single-exon calls per
assembly, nearly all in partial copies or recurring in other assemblies;
79 are one-off calls in a gene's best copy. The Python poa needs orfedit
0.2.0 and transsplice 0.3.0: older ones cannot read the profiles that
record editing sites, and poa stops with a message saying so.

Read frameshifts in spliced genes with care. In the DToL mitochondria
(transsplice 0.3.3, with rpl2's short form below) 2.5% of reconstructed
genes carry one: rpl2 10%, rps3 8%, rps10 4%, nad7 3%, ccmFc and nad5 1%.
Many sit at positions shared by many assemblies, so a high
`dtol_assemblies` there says the gene differs from the template at that
point in that lineage, not that the assembly is wrong. Mitochondrial rpl2
is about 550 residues in monocots and early-diverging angiosperms but ends
about 40 codons into exon 2 in eudicots, where the rest of the protein is
encoded in the nucleus. The template is the long form, so a eudicot rpl2
was read on past its stop into the remnant of the old 3' end through a
frame change (Brassicaceae: 24 of 26 called with a frameshift, 390
residues against RefSeq's 349). poa now reconstructs such a gene again in
one reading frame and takes it when it is complete with an exon 2 of at
most 200 bp: 58 eudicot rpl2 on the dataset, exon 2 54-171 bp. In plastids
fewer than 1% of reconstructed genes have one (rps16 3%, clpP 1%).

## Exon placement

Where transsplice puts exons was checked on the 24 RefSeq genomes the
templates come from (11 mito, 13 plastid), each run with templates built
without it (`build/exon_val`, `build/exon_impl`): 89% of 477 exons have
both ends within 3 bp of GenBank's (mito 86%, plastid 92%) and 68% are
base-exact; exons of 30 bp or less 15 of 16; last exons end exactly at
the stop codon in 142 of 169 and first exons start exactly at the start
codon in 166 of 178. Before these changes the same test gave 65% (no
exon of 30 bp or less right). What changed: the exon-slot profiles
(`00_build_exon_profiles.py`, see CHANGELOG), and in transsplice a
whole-contig and a next-to-the-neighbours search for every short exon,
decided by the whole-gene alignment and intron ends, and gene ends held
to the start and stop codon.

Where a single-exon gene starts. The alignment starts a gene wherever
the profile's first columns match, which is not always a start codon. A
gene whose first aligned codon is not ATG (or ACG, which an edit makes
AUG) now starts at the nearest ATG within 10 codons: upstream, in an
open frame, or downstream at a column whose references can start with
Met; failing that, the nearest ACG. On 19 RefSeq angiosperm mitogenomes
and 13 RefSeq plastomes, starts within 3 bp of the annotation went from
384 to 401 of 457 (mito) and from 564 to 613 of 671 (plastid), with one
made wrong.

Where a single-exon gene ends. A reading frame ends at its first stop
codon, and orfedit no longer lets an alignment step over one to reach
the profile's last columns, as it did wherever a gene ended a few
residues before its profile. With no stop right after the aligned
protein, the first one within 50 codons ends the gene. A stop the
protein goes on matching beyond (a pseudogene, a stop the lineage edits
away, an error) is kept inside the gene and reported: `*` in the
protein and `n_internal_stops` in `tables/edited_gene_calls.tsv`
(`reconstructed_genes.tsv` for spliced genes), `n_internal_stops` on
the gene's mRNA in the GFF. And a gene is not read through an internal
stop or a frame change with fewer than 25 profile columns before or
after it: it starts after it, or ends before it in its own frame, since
one that buys only the profile's last few columns cannot be told from a
gene that ends differently there. Such a frame change is still reported
- a row of `tables/frameshifts.tsv` with `near_end` true, a `frameshift`
feature with `near_end=true` in the GFF - because an indel there is as
worth checking against the reads as any other (leaving them out, 83% of
planted indels were found in place of 95%). A gene that runs out of the window it is
looked for in (the hit plus 300 bp each side) is looked for again in a
longer one: rbcL, whose HMM is the gene's first half, used to stop at
codon 341.

On 19 RefSeq angiosperm mitogenomes and 12 RefSeq plastomes, with the
same profiles before and after (`build/rnaedit/ends`), single-exon
genes ending within 3 bp of the annotated stop went from 397 to 443 of
457 (mito) and from 558 to 621 of 626 (plastid), and the frame changes
called in those mito genes from 23 to 3; one end that was right is now
wrong (Liriodendron sdh4, an edit-made stop a codon past the profile's
end; with the references rebuilt since, its profile ends at that stop
and the end is right again). On 153 DToL
assemblies, single-exon genes ending at a stop went from 10,728 to
11,479 of 11,608 and the frame changes their genes are read through
from 234 to 184 (105 more, near a gene's end, are reported and not
followed); spliced genes complete went from 3,179 to 3,187 of 3,252;
81 single-exon and 25 spliced genes have an internal stop. Of 1-bp
indels planted in real genes as many are found as before (single-exon
94.9% of 1,500 against 94.7%; spliced mito 90.2% of 768, plastid 77.3%
of 894, against 90.2% and 77.0%). A
gene that ends before its profile's tail no longer counts as aligned
end to end - it used to by the step over its stop - so that count falls
where a profile's tail is longer than a species' gene (ccmC in every
moss; sdh4, rps19, rps14 and ccmC in angiosperms).

What is still wrong, mostly: genes whose exon count differs from the
template's (cox2 with one intron or two, an intron lost in a lineage),
and gene ends the references disagree on (ccmFc, rpl2). Liverworts and
hornworts are reconstructed on the angiosperm templates, as are ferns,
horsetails and clubmosses unless their lineage is given (below).

The recurrence table leaves out the 54 DToL assemblies resolved with
gfatk before 0.6.3, whose contigs repeat each graph overlap: they are
2.5% of the assemblies and had 8% of the single-exon calls.

## Circular contigs

A circular genome given as linear sequence starts at an arbitrary base,
and a gene through that base would be called as two partial genes, one
at each end. When `poa run` finds the same gene at both ends of a contig
(one not marked `circular=false` by oatk), it moves that contig's origin
into its longest gene-free stretch, annotates it again, and maps
everything back onto the sequence you gave it. It looks for such genes in
the nhmmscan and rRNA calls, before tRNAscan-SE runs (oatkDB has tRNA
models too), so only that organelle's nhmmscan is run again; a tRNA only
tRNAscan-SE calls across an origin moves it a second time. In the output the gene is one feature
with its end past the contig's length (GFF3's convention for features
across the origin of an `Is_circular=true` sequence). With a GFA it
leaves the contig as it is and warns, since the unitig coordinates
depend on the assembler's origin.
