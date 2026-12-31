# Reference data

Everything poa reads is in the repository, and the Rust binary has it built in: nothing to
download, and no oatk install. The binary unpacks it into `~/.cache/poa` (or `$POA_CACHE`) on
its first run. These are the files, under `src/poa/`:

- `src/poa/data/oatkdb/` - oatkDB's Viridiplantae mito and plastid
  gene-family HMM databases (`viridiplantae_mito_v20250217`,
  `viridiplantae_pltd_v20260928`), built with
  [OatkDB](https://github.com/c-zhou/OatkDB)'s `oatkdb` (MIT; see `NOTICE`
  there). Decompressed into `~/.cache/poa` (or `$POA_CACHE`) on first use,
  and `hmmpress`'d there by the Python poa. To use your own build instead, set
  `OATKDB_MITO_FAM` / `OATKDB_PLTD_FAM` to a `.fam` (pressed, for the Python poa).
- `src/poa/data/rrna/plant.hmm` - the rRNA models (barrnap's bacterial
  16S/23S/5S plus Rfam's RF00001 5S; see `NOTICE` there), run with
  `nhmmer` by `denovo_annotation/rrna_nhmmer.py`, a port of the
  `barrnap --kingdom plant` set-up this pipeline was validated with.
  barrnap itself isn't needed.
- `src/poa/pipeline/trans_splicing/reference/` - angiosperm RefSeq
  mitogenomes (`genbank/`), their verified exon sets (`raw/`, with
  `junctions.tsv`), spliced genes of DToL angiosperms with the editing
  their RNA-seq shows applied (`raw_rna/`), and the exon/whole-gene
  templates `transsplice` runs with (`profiles/`), built from the loci
  whose proteins are the edited ones. `src/00a_fetch_references.py`
  regenerates `genbank/` and the cis-gene `raw/` files from NCBI;
  `src/00_build_exon_profiles.py` rebuilds the templates. `plastid/` is
  the same for the plastid genes.
- `src/poa/pipeline/editing/reference/profiles_refseq/` - `orfedit`
  profiles for the single-exon mito genes, built from the RefSeq
  angiosperm mitogenomes annotated with edited proteins and from
  RNA-edited genes of DToL angiosperms
  (`reference/lineages/angiosperm/`, which also holds the plastid
  profiles built from such genes), and for the two pieces of split ccmFn
  (ccmFn1/ccmFn2), from 10 Brassicaceae and Allium cepa. These come
  first.
- `src/poa/pipeline/editing/reference/profiles/` - `orfedit` profiles built
  from the DToL dataset's own gene calls, for a gene the others lack.
- Moss and liverwort references, under `lineages/moss/` and
  `lineages/liverwort/` in both of the above: exon templates and editing
  profiles built from 20 moss and 27 liverwort RefSeq mitogenomes (cached
  in the same `genbank/`), and plastid ones from 26 moss and 30 liverwort
  RefSeq plastomes (`plastid/`, `pltd/`, `refseq_proteins.pltd.fasta`).
  See "Reference lineage" below.
- Fern, horsetail and clubmoss references, under `lineages/fern/`,
  `lineages/horsetail/` and `lineages/lycophyte/`: genes with the editing
  RNA-seq shows applied (`raw_rna/`, `rna_proteins.fasta`, each with a
  README) - of Darwin Tree of Life assemblies for fern (mostly) and
  horsetail, of a RefSeq genome and Darwin Tree of Life assemblies for
  clubmoss. Each has plastid references as well (`lineages/<x>/plastid/`,
  `lineages/<x>/pltd/`). Picked by `--lineage auto` or forced.

In the Python poa, cluster-specific paths (tRNAscan-SE config, mafft's `MAFFT_BINARIES`) are
env-var overridable (`TRNASCAN_CONF`, `MAFFT_BINARIES`) and ignored when
they don't exist, so a conda install needs none of them.
