# DNA from the other organelle

Seed-plant mitogenomes carry plastid DNA, from a few hundred bases to tens
of kilobases, and a plastome now and then carries mitochondrial DNA.
Gene calling searches each organelle only with its own gene models, so
`poa run` finds none of this unless asked. Two options, both off by
default, look for it, and their findings go into the GFFs as
`biological_region` features and into `tables/organelle_transfers.tsv`.

`--cross-search` searches each organelle's contigs with the other
organelle's oatkDB models as well (one more nhmmscan). A hit counts only
when it beats every one of the organelle's own models on the same stretch
by at least 10 bits. A plastid psbA in a mitogenome is reported, but the
mitogenome's own rrn18 hit by the plastid rrn16 model, or its rpl2 by the
plastid rpl2 model, is not, because its own models fit it better. Each
feature found this way is the other organelle's gene, or a piece of it:
`plastid_derived=true` in a mitogenome and `mito_derived=true` in a
plastome, with the model's name, its share of the model
(`model_coverage`), the E-value and the best score the organelle's own
models reach there (`own_best_score`). It needs only one organelle.

`--cross-align` needs both organelles. It aligns the plastid
contigs to the mito contigs with dc-megablast, E-value below 1e-10 (the
binary with mmat's, which found the same alignments as BLAST+'s
`blastn -task dc-megablast` on the 10 test runs that use it; the Python
poa runs blastn) and reports every alignment of at least 100 bp at 80% identity or
more, in both GFFs, as a stretch `shared_with` the other organelle, with
where it lies there (`other_region`, `orientation`, `identity`). Below 80%
identity the alignments are almost all between the two organelles' rRNA
genes, which are related from long before any transfer. An alignment does
not say which way the DNA moved, so these stretches are not marked
derived. A `--cross-search` gene inside one says which way that part went.
On five test samples the alignments held 132 of the 143 plastid genes
(150 bp or longer) that `--cross-search` found in the mitogenomes;
minimap2 held 81 of them, which is why this step uses dc-megablast.

| sample | plastid genes or pieces in the mitogenome | shared stretches (mito bp) | mito genes in the plastome |
| --- | --- | --- | --- |
| *Arabidopsis thaliana* | 15 | 13 (5,178) | none |
| *Daucus carota* | 39 | 21 (47,858) | a cox1 piece in both inverted-repeat copies |
| *Vitis vinifera* | 82 | 25 (60,549) | none |

The carrot cox1 piece is consistent with the mitochondrial DNA known to
sit in carrot's plastid inverted repeat. The searches took 15 to 31 seconds
of these runs' 6 to 19 minutes (2 cores). The genes both organelles
have (rpl2, rpl16, rps3, rps4, rps12, rps14, rps19) are checked whatever
the options: a call whose protein fits the other organelle's references at
least twice as well as its own has `plastid_derived=true` or
`mito_derived=true` on its gene.
