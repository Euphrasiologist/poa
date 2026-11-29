"""Run `transsplice` over every species' calls for the genes in
reference_genes.GENES - trans-spliced (nad1/nad2/nad5/rps3) and, since
2026-09-29, cis-spliced ones too (transsplice classifies each junction
cis/trans per species) - reconstructing full-length genes from their per-exon
`.ctg.bed` hits.

Unlike editing.scan (best-scoring hit only per gene), every
raw `.ctg.bed` row for these genes is a candidate exon fragment here - all
of them go into the manifest, and `transsplice` itself does the
merging/assignment (see its README).

Each species uses the exon templates of its lineage (common/lineage.py), as
recorded by editing.scan in editing/results/lineage.tsv:
mosses get reference/lineages/moss/profiles/, whose exon counts are the
moss ones (nad1 3 exons, not 5). A gene with no template in the species'
lineage (moss rps10, lost from moss mitogenomes) isn't reconstructed.
Without lineage.tsv, or with --lineage, one lineage is used for all.

Plastid genes with introns (reference_genes.PLASTID_SPLICED: atpF, clpP,
ndhA, ndhB, rpl2, rpoC1, rps12, rps16, ycf3) are reconstructed the same
way from one template set built from 13 RefSeq plastomes across land
plants (reference/plastid/).

With transsplice >= 0.3.0 the exons and the joined CDS may change reading
frame (--frameshift-penalty), and each frameshift is a row of
reconstructed_frameshifts.tsv: exon slot, the skipped bases' genomic
start/end, n_bases (1 or 2) and the whole-gene profile column.

Output: analysis/trans_splicing/results/reconstructed_genes.tsv
        analysis/trans_splicing/results/reconstructed_exons.tsv
        analysis/trans_splicing/results/reconstructed_junctions.tsv
        analysis/trans_splicing/results/reconstructed_edits.tsv
        analysis/trans_splicing/results/reconstructed_frameshifts.tsv

Library use: reconstruct(root, ...) - everything passed in, StageError on
failure. src/01_reconstruct.py is the command-line wrapper (main() here).
"""

from __future__ import annotations

import argparse
import logging
import math
import os
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from poa import PIPELINE_DIR
from poa.pipeline.common import io_utils
from poa.pipeline.common import lineage as lin
from poa.pipeline.common import species_discovery as sd
from poa.pipeline.common.errors import StageError
from poa.pipeline.common.tools import cargo_tool
from poa.pipeline.editing.scan import DEFAULT_INTERNAL_STOP_PENALTY, PLASTID_STOP_EDIT_END_MARGIN, add_recurrence, supports_option
from poa.pipeline.trans_splicing.reference_genes import (
    GENES,
    LINEAGE_MITOGENOMES,
    LINEAGE_PLASTID,
    PLASTID_SHORT_FIRST_EXON,
    PLASTID_SPLICED,
    mito_spliced,
    reference_dir,
)
from poa.pipeline.common.log import setup_logging

log = logging.getLogger(__name__)

DEFAULT_THREADS = 4
DEFAULT_MERGE_DISTANCE = 5000
DEFAULT_JUNCTION_DISTANCE_THRESHOLD = 10000
DEFAULT_EXON_FLANK = 60
OUT_NAMES = [
    "reconstructed_genes",
    "reconstructed_exons",
    "reconstructed_junctions",
    "reconstructed_edits",
    "reconstructed_frameshifts",
]
ORGANELLES = ("mito", "pltd")
# transsplice's cost of a frame change inside a gene (as editing's orfedit)
DEFAULT_FRAMESHIFT_PENALTY = 20.0
# transsplice's cost of a junction that comes out trans - exons far apart
# or on opposite strands of one contig - times the share of the template's
# RefSeq references in which it is cis (the template's junctions.tsv,
# exon_profiles.write_junction_counts). Without it a gene was joined from
# diverged copies of itself (plastid clpP in Aquilegia, two intronless
# copies 16 kb apart) or took a chance match of a short exon tens of kb
# away (plastid rps12 exon 3). transsplice >= 0.3.2; 0 for none.
DEFAULT_TRANS_JUNCTION_PENALTY = 60.0
# (near_end: transsplice >= 0.3.3; always false here, since poa gives it no
# end margin - see scan.DEFAULT_END_MARGIN)
# Mitochondrial rpl2 has two forms in angiosperms. In monocots and the
# early-diverging angiosperms it is about 550 residues (RefSeq Oryza 502,
# Liriodendron 554, Nymphaea 550); in eudicots it ends about 40 codons into
# exon 2 (Arabidopsis 349, Nicotiana 331, Vitis 334; exon 2 66-133 bp), the
# rest of the protein encoded in the nucleus. The template is the long form,
# so in a eudicot transsplice read exon 2 on past its stop into the remnant
# of the old 3' end, through a frame change: on the DToL dataset 123 of 714
# native mito rpl2 carried a frameshift call, Brassicaceae 24 of 26 (protein
# 390 residues against RefSeq's 349, exon 2 302 bp against 133). A gene
# here with a frame change in that exon is reconstructed again in one
# reading frame, reading no stop through, and that gene is taken when it is
# complete and the exon no longer than the truncated form's: 58 of the 110
# such rpl2 on the dataset, all eudicots (exon 2 54-171 bp, protein 183-347
# residues). The rest (incomplete in one frame, or a longer exon 2) keep
# their frame change.
TRUNCATED_FORMS = {("mito", "rpl2"): (2, 200)}  # (organelle, gene) -> (its exon, the most bp the short form gives it)
FRAMESHIFT_COLUMNS = [
    "species", "organelle", "gene", "slot", "contig", "start", "end", "n_bases", "profile_column", "window_start", "window_end",
    "near_end",
]  # fmt: skip


@dataclass(frozen=True)
class ReconstructResult:
    tables: dict[str, Path]  # OUT_NAMES -> results/<name>.tsv


def template_lineage(name: str) -> str:
    """The lineage whose exon templates `name` uses: its own if it has any
    (fern has, though it borrows the angiosperm editing profiles), else
    those of the lineage it borrows from."""
    own = lin.trans_splicing_reference(PIPELINE_DIR, name) / "profiles"
    return name if name in LINEAGE_MITOGENOMES and any(own.glob("*/whole_gene.pssm")) else lin.reference(name)


def on_lineage_plastid_templates(row: dict, lineage: str) -> bool:
    """Is this plastid manifest row on `lineage`'s own plastid templates?"""
    if lineage not in LINEAGE_PLASTID:
        return False
    return Path(row["template_dir"]).parent == reference_dir(PIPELINE_DIR, "pltd", lineage) / "profiles"


def build_manifest(
    root: Path,
    gene_calls: pd.DataFrame,
    species_filter: set | None,
    lineage_of: dict[str, str],
    default_lineage: str,
    organelles: list[str] | tuple[str, ...] = ("mito",),
) -> list[dict]:
    """organelles: mito genes (GENES) take their species' lineage's
    templates, plastid ones (PLASTID_SPLICED) the one plastid set."""
    rows = []
    templates = {}
    # every lineage with reference genomes; one that borrows another's
    # references (fern, for editing) still has its own exon templates
    for name in LINEAGE_MITOGENOMES:
        profiles_dir = lin.trans_splicing_reference(PIPELINE_DIR, name) / "profiles"
        # a lineage's own spliced genes (fern atp1, cox1, rps14) included
        templates[name] = {
            g: profiles_dir / g for g in mito_spliced(name) if (profiles_dir / g / "whole_gene.pssm").exists()
        }
    plastid_dir = reference_dir(PIPELINE_DIR, "pltd") / "profiles"
    plastid = {g: plastid_dir / g for g in PLASTID_SPLICED if (plastid_dir / g / "whole_gene.pssm").exists()}
    # a lineage's own plastid templates (fern), for the genes it has them for
    plastid_own = {}
    for name in LINEAGE_PLASTID:
        own_dir = reference_dir(PIPELINE_DIR, "pltd", name) / "profiles"
        plastid_own[name] = {g: own_dir / g for g in PLASTID_SPLICED if (own_dir / g / "whole_gene.pssm").exists()}
    missing = set(GENES) - set(templates[lin.DEFAULT_LINEAGE])
    if "pltd" in organelles:
        missing |= {f"pltd {g}" for g in set(PLASTID_SPLICED) - set(plastid)}
    if missing:
        log.warning(f"no template for {sorted(missing)} - run trans_splicing/src/00_build_exon_profiles.py first")

    for organelle in organelles:
        # every gene some lineage reconstructs; a species' lineage without
        # a template for one leaves it out (manifest_rows)
        genes = PLASTID_SPLICED if organelle == "pltd" else mito_spliced()
        sub = gene_calls[(gene_calls["organelle"] == organelle) & (gene_calls["gene"].isin(genes))]
        data_root = sd.repo_data_root(root, organelle)
        if not data_root.is_dir():
            continue
        rows += manifest_rows(sub, organelle, data_root, species_filter, lambda species, gene: (
            plastid_template(plastid, plastid_own, lineage_of.get(species, default_lineage), gene)
            if organelle == "pltd"
            else templates[template_lineage(lineage_of.get(species, default_lineage))].get(gene)
        ))
    return rows


def plastid_template(shared: dict, own: dict, lineage: str, gene: str) -> Path | None:
    """The template a plastid gene of a `lineage` species is reconstructed
    on: the lineage's own, else the shared one - except a short-first-exon
    gene (PLASTID_SHORT_FIRST_EXON) of a lineage with plastid templates of
    its own (LINEAGE_PLASTID), which stays a single-exon gene on the
    lineage's editing profiles unless the lineage has a template for it."""
    mine = own.get(lineage, {})
    if gene in mine:
        return mine[gene]
    if gene in PLASTID_SHORT_FIRST_EXON and lineage in LINEAGE_PLASTID:
        return None
    return shared.get(gene)


def manifest_rows(sub: pd.DataFrame, organelle: str, data_root: Path, species_filter: set | None, template_of) -> list:
    rows = []
    fasta_cache: dict[str, str | None] = {}
    for row in sub.itertuples():
        if species_filter is not None and row.species not in species_filter:
            continue
        template = template_of(row.species, row.gene)
        if template is None:
            continue
        if row.species not in fasta_cache:
            r = sd.resolve_species(data_root / row.species, organelle)
            fasta_cache[row.species] = r.ctg_fasta if r.status == "ok" else None
        fasta_path = fasta_cache[row.species]
        if fasta_path is None:
            continue
        rows.append(
            {
                "species": row.species,
                "organelle": organelle,
                "gene": row.gene,
                "fasta": fasta_path,
                "template_dir": str(template),
                "contig": row.contig_id,
                "start": int(row.start),
                "end": int(row.end),
                "strand": row.strand,
            }
        )
    return rows


def transsplice_version(transsplice: str) -> tuple[int, ...] | None:
    out = subprocess.run([transsplice, "--version"], capture_output=True, text=True).stdout
    m = re.search(r"(\d+)\.(\d+)\.(\d+)", out)
    return tuple(map(int, m.groups())) if m else None


def supports_intron_bounds(transsplice: str) -> bool:
    """transsplice >= 0.3.5 (a template's introns.tsv bounds its introns)."""
    v = transsplice_version(transsplice)
    return v is not None and v >= (0, 3, 5)


def supports_frameshifts(transsplice: str) -> bool:
    """transsplice >= 0.3.0 (frame changes, --frameshifts-out)."""
    out = subprocess.run([transsplice, "--version"], capture_output=True, text=True).stdout
    m = re.search(r"(\d+)\.(\d+)\.(\d+)", out)
    return m is not None and tuple(map(int, m.groups())) >= (0, 3, 0)


def write_manifest(rows: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = ["species", "organelle", "gene", "fasta", "template_dir", "contig", "start", "end", "strand"]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")


def truncated_forms(tables: dict[str, pd.DataFrame], order: list, run_batch) -> int:
    """TRUNCATED_FORMS: genes with a frame change in the exon that their
    short form ends in, reconstructed again in one reading frame; where that
    gene is complete and the exon no longer than the short form's, it
    replaces the first gene in `tables` (in place). Returns how many did."""
    shifts = tables["reconstructed_frameshifts"]
    candidates = {
        (r.species, r.organelle, r.gene)
        for r in shifts.itertuples()
        if (r.organelle, r.gene) in TRUNCATED_FORMS and str(r.slot) == str(TRUNCATED_FORMS[(r.organelle, r.gene)][0])
    }
    if not candidates:
        return 0
    again: dict[str, list[pd.DataFrame]] = {name: [] for name in OUT_NAMES}
    for n, (key, group_rows) in enumerate(order):
        sub = [r for r in group_rows if (r["species"], r["organelle"], r["gene"]) in candidates]
        if sub:
            out = run_batch(key, sub, f".in_frame{n}", in_frame=True)
            for name in OUT_NAMES:
                again[name].append(out[name])
    redo = {name: pd.concat(again[name], ignore_index=True) for name in OUT_NAMES}
    exons = redo["reconstructed_exons"]
    taken = set()
    for r in redo["reconstructed_genes"].itertuples():
        slot, max_bp = TRUNCATED_FORMS[(r.organelle, r.gene)]
        ex = exons[(exons.species == r.species) & (exons.organelle == r.organelle) & (exons.gene == r.gene) & (exons.slot == str(slot))]
        if str(r.complete).lower() == "true" and len(ex) == 1 and int(ex.iloc[0].end) - int(ex.iloc[0].start) <= max_bp:
            taken.add((r.species, r.organelle, r.gene))
    for name in OUT_NAMES:
        t, add = tables[name], redo[name]
        on = lambda df: [k in taken for k in zip(df.species, df.organelle, df.gene)]  # noqa: E731
        tables[name] = pd.concat([t[[not x for x in on(t)]], add[on(add)]], ignore_index=True)
    log.info(
        f"reconstruct: {len(taken)} of {len(candidates)} genes with a frame change in their short form's exon "
        f"({', '.join(sorted({g for _, _, g in candidates}))}) taken in that form, in one reading frame"
    )
    return len(taken)


def reconstruct(
    root: Path,
    *,
    gene_calls: Path | None = None,
    species: set[str] | None = None,
    threads: int = DEFAULT_THREADS,
    merge_distance: int = DEFAULT_MERGE_DISTANCE,
    junction_distance_threshold: int = DEFAULT_JUNCTION_DISTANCE_THRESHOLD,
    exon_flank: int = DEFAULT_EXON_FLANK,
    lineage: str = "auto",
    organelles: list[str] | tuple[str, ...] = ORGANELLES,
    frameshift_penalty: float = DEFAULT_FRAMESHIFT_PENALTY,
    known_edit_penalty: float = lin.KNOWN_EDIT_PENALTY,
    novel_edit_penalty: float = lin.NOVEL_EDIT_PENALTY,
    trans_junction_penalty: float = DEFAULT_TRANS_JUNCTION_PENALTY,
) -> ReconstructResult:
    """Reconstruct the spliced genes under data root `root` (mito GENES,
    plastid PLASTID_SPLICED, for `organelles`).

    gene_calls: a gene_calls.tsv-shaped table (default: the data root's
    denovo_annotation/results/gene_calls.tsv). species: only these species,
    merged into the existing result tables. lineage: "auto" takes each
    species' templates from editing's lineage.tsv; any of
    common/lineage.LINEAGES forces it."""
    root = Path(root)
    analysis_dir = root / "analysis"
    if lineage not in lin.CHOICES:
        raise ValueError(f"unknown lineage {lineage!r}; expected one of {lin.CHOICES}")
    transsplice = cargo_tool("transsplice")

    gene_calls_path = (
        Path(gene_calls) if gene_calls else analysis_dir / "denovo_annotation" / "results" / "gene_calls.tsv"
    )
    if not gene_calls_path.exists():
        raise StageError(
            f"missing {gene_calls_path} - run denovo_annotation/src/04_build_gene_calls.py first (or pass --gene-calls)"
        )
    calls = pd.read_csv(gene_calls_path, sep="\t")

    lineage_of = lin.load(analysis_dir) if lineage == "auto" else {}
    # the species editing corrected at the editing-site costs (lin.follows_sites)
    site_species = lin.load_site_species(analysis_dir)
    if lineage_of is None:
        log.warning(
            f"no {lin.table_path(analysis_dir)} (run editing/src/01_scan_editing.py first) - "
            f"using {lin.DEFAULT_LINEAGE} templates for every species"
        )
        lineage_of = {}
    default_lineage = lin.DEFAULT_LINEAGE if lineage == "auto" else lineage

    rows = build_manifest(root, calls, species, lineage_of, default_lineage, organelles)
    # The short-first-exon plastid genes need a transsplice that bounds
    # their intron (introns.tsv, 0.3.5); an older one places the 2-codon
    # exon at any match within 5 kb, so they stay single-exon genes
    if not supports_intron_bounds(transsplice) and any(r["gene"] in PLASTID_SHORT_FIRST_EXON for r in rows):
        log.warning(
            f"reconstruct: {transsplice} is older than 0.3.5 (intron bounds) - "
            f"{', '.join(PLASTID_SHORT_FIRST_EXON)} stay single-exon genes"
        )
        rows = [r for r in rows if not (r["organelle"] == "pltd" and r["gene"] in PLASTID_SHORT_FIRST_EXON)]
    if not rows:
        raise StageError("empty manifest - nothing to reconstruct")

    work_dir = analysis_dir / "trans_splicing" / "work"
    results_dir = analysis_dir / "trans_splicing" / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    # transsplice writes these paths itself (truncating), so a species-scoped
    # run must not point it straight at results_dir - it'd truncate the
    # shared tables down to just the scoped species. Write to work_dir
    # instead, then merge_species_scoped_tsv decides how that relates to
    # what's already in results_dir (see its docstring).
    work_outs = {name: work_dir / f"{name}.new.tsv" for name in OUT_NAMES}
    if math.isfinite(frameshift_penalty) and not supports_frameshifts(transsplice):
        log.warning(f"reconstruct: {transsplice} is older than 0.3.0 - no frameshift calls")
        frameshift_penalty = math.inf

    # One transsplice run per editing model: species of a lineage with a
    # stop read-through cost (fern) apart from the rest, as the cost is an
    # option of the whole batch.
    # Other U-to-C edits (lin.reverse_edit_penalty) only for mito genes on
    # the lineage's own templates, so those go in a batch apart from the
    # species' plastid genes.
    # The same goes for the junction slide (lin.junction_slide), which an
    # older transsplice simply lacks.
    can_slide = supports_option(transsplice, "--junction-slide")
    if trans_junction_penalty > 0 and not supports_option(transsplice, "--trans-junction-penalty"):
        log.warning(f"reconstruct: {transsplice} has no --trans-junction-penalty (0.3.2) - cis junctions not preferred")
        trans_junction_penalty = 0.0
    # the bundled angiosperm templates carry their editing sites in a 21st
    # column, which a transsplice without --novel-edit-penalty cannot read
    # and a stop inside a gene is aligned at a cost and shown, as in editing
    # (scan.DEFAULT_INTERNAL_STOP_PENALTY), not stepped over. (No end
    # margin: see scan.DEFAULT_END_MARGIN.)
    for option in ("--novel-edit-penalty", "--internal-stop-penalty"):
        if not supports_option(transsplice, option):
            raise StageError(f"{transsplice} is too old for this poa (no {option}): transsplice 0.3.0 is needed")
    # And a lineage's own cost of a C-to-U edit (lin.edit_penalty), for its
    # genes on its own templates, mito or plastid (moss).
    # And the editing-site costs, for the species editing found to edit
    # where the default references do (templates without sites ignore them).
    # And a plastid gene whose stops are read through reads none in its
    # last exon's and whole profile's last columns
    # (scan.PLASTID_STOP_EDIT_END_MARGIN; transsplice >= 0.3.4), so those
    # are a batch apart too.
    stop_margin_ok = supports_option(transsplice, "--stop-edit-end-margin")
    groups: dict[tuple, list[dict]] = {}
    for row in rows:
        name = lineage_of.get(row["species"], default_lineage)
        own = row["organelle"] == "mito" and template_lineage(name) == name
        # (not for plastid genes, even on the lineage's own plastid
        # templates: held out by genus on 11 ferns, other U-to-C edits
        # found 91% of plastid U-to-C sites against 77%, but 42% of the
        # U-to-C calls were in the RNA against 89%)
        key = (
            lin.stop_edit_penalty(name),
            lin.reverse_edit_penalty(name) if own else None,
            lin.junction_slide(name) if own and can_slide else None,
            (
                lin.edit_penalty(name)
                if (template_lineage(name) == name if row["organelle"] == "mito" else on_lineage_plastid_templates(row, name))
                else None
            ),
            row["species"] in site_species and template_lineage(name) == lin.DEFAULT_LINEAGE,
            (
                PLASTID_STOP_EDIT_END_MARGIN
                if lin.stop_edit_penalty(name) is not None and row["organelle"] == "pltd" and stop_margin_ok
                else None
            ),
        )
        groups.setdefault(key, []).append(row)
    if not can_slide and any(lin.junction_slide(lineage_of.get(r["species"], default_lineage)) for r in rows):
        log.warning(f"reconstruct: {transsplice} has no --junction-slide - exon junctions are not slid")
    for i, option in enumerate(("--stop-edit-penalty", "--reverse-edit-penalty")):
        if any(key[i] is not None for key in groups) and not supports_option(transsplice, option):
            raise StageError(f"the fern lineage needs a transsplice with {option}; {transsplice} has none")
    order = sorted(groups.items(), key=lambda g: tuple((v is not None, v or 0) for v in g[0]))

    def run_batch(key: tuple, group_rows: list[dict], tag: str, in_frame: bool = False) -> dict[str, pd.DataFrame]:
        """transsplice scan-batch over `group_rows` with the options of
        group `key`; `in_frame`: no frame change and no stop read through
        (TRUNCATED_FORMS). The output tables, as strings."""
        stop, reverse, slide, edit, sites, stop_margin = key
        manifest_path = work_dir / f"manifest{tag}.tsv"
        write_manifest(group_rows, manifest_path)
        log.info(
            f"reconstruct: manifest has {len(group_rows)} fragment rows -> {manifest_path}"
            + (f" (stop read-through at {stop})" if stop is not None else "")
            + (f" (other U-to-C edits at {reverse})" if reverse is not None else "")
            + (f" (junction slide {slide})" if slide is not None else "")
            + (f" (C-to-U edits at {edit})" if edit is not None else "")
            + (f" (editing sites: {known_edit_penalty} at a known column, {novel_edit_penalty} elsewhere)" if sites else "")
            + (f" (no stop read through in the last {stop_margin} columns)" if stop_margin else "")
            + (" (in one reading frame)" if in_frame else "")
        )
        outs = {name: work_dir / f"{name}.new{tag}.tsv" for name in OUT_NAMES}
        cmd = [
            transsplice,
            "scan-batch",
            "--manifest",
            str(manifest_path),
            "--genes-out",
            str(outs["reconstructed_genes"]),
            "--exons-out",
            str(outs["reconstructed_exons"]),
            "--junctions-out",
            str(outs["reconstructed_junctions"]),
            "--edits-out",
            str(outs["reconstructed_edits"]),
            "--threads",
            str(threads),
            "--merge-distance",
            str(merge_distance),
            "--junction-distance-threshold",
            str(junction_distance_threshold),
            "--exon-flank",
            str(exon_flank),
        ]
        if math.isfinite(frameshift_penalty) and not in_frame:
            cmd += [
                "--frameshift-penalty",
                str(frameshift_penalty),
                "--frameshifts-out",
                str(outs["reconstructed_frameshifts"]),
            ]
        else:
            cmd += ["--frameshift-penalty", "inf"]
            pd.DataFrame(columns=FRAMESHIFT_COLUMNS).to_csv(outs["reconstructed_frameshifts"], sep="\t", index=False)
        if stop is not None:
            cmd += ["--stop-edit-penalty", str(stop)]
        if stop_margin:
            cmd += ["--stop-edit-end-margin", str(stop_margin)]
        if reverse is not None:
            cmd += ["--reverse-edit-penalty", str(reverse)]
        if slide is not None:
            cmd += ["--junction-slide", str(slide)]
        if edit is not None:
            cmd += ["--edit-penalty", str(edit)]
        if sites:
            cmd += ["--known-edit-penalty", str(known_edit_penalty), "--novel-edit-penalty", str(novel_edit_penalty)]
        if not in_frame:  # (transsplice's default, inf: no stop read through)
            cmd += ["--internal-stop-penalty", str(DEFAULT_INTERNAL_STOP_PENALTY)]
        if trans_junction_penalty > 0:
            cmd += ["--trans-junction-penalty", str(trans_junction_penalty)]
        proc = subprocess.run(cmd)
        if proc.returncode != 0:
            raise StageError(f"transsplice scan-batch failed (exit {proc.returncode})")
        return {name: pd.read_csv(outs[name], sep="\t", dtype=str) for name in OUT_NAMES}

    parts: dict[str, list[pd.DataFrame]] = {name: [] for name in OUT_NAMES}
    for n, (key, group_rows) in enumerate(order):
        out = run_batch(key, group_rows, "" if len(groups) == 1 else f".{n}")
        for name in OUT_NAMES:
            parts[name].append(out[name])
    tables_new = {name: pd.concat(parts[name], ignore_index=True) for name in OUT_NAMES}
    taken = truncated_forms(tables_new, order, run_batch)
    if len(groups) > 1 or taken:
        for name in OUT_NAMES:
            tables_new[name].to_csv(work_outs[name], sep="\t", index=False)

    shifts = pd.read_csv(work_outs["reconstructed_frameshifts"], sep="\t")
    lineages = {sp: lineage_of.get(sp, default_lineage) for sp in shifts["species"].unique()}
    own_plastid_genes = {
        (r["species"], r["gene"])
        for r in rows
        if r["organelle"] == "pltd" and on_lineage_plastid_templates(r, lineage_of.get(r["species"], default_lineage))
    }
    add_recurrence(
        shifts, lineages, source="reconstruction", reference_of=template_lineage, own_plastid=own_plastid_genes
    ).to_csv(
        work_outs["reconstructed_frameshifts"], sep="\t", index=False
    )
    tables = {name: results_dir / f"{name}.tsv" for name in OUT_NAMES}
    for name in OUT_NAMES:
        io_utils.merge_species_scoped_tsv(tables[name], work_outs[name], species)
    log.info(f"reconstruct: merged into {results_dir} ({'species-scoped' if species else 'full rewrite'})")
    return ReconstructResult(tables=tables)


def main(argv: list[str] | None = None) -> int:
    setup_logging()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species-list", default=None)
    ap.add_argument("--threads", type=int, default=DEFAULT_THREADS)
    ap.add_argument("--merge-distance", type=int, default=DEFAULT_MERGE_DISTANCE)
    ap.add_argument("--junction-distance-threshold", type=int, default=DEFAULT_JUNCTION_DISTANCE_THRESHOLD)
    ap.add_argument("--exon-flank", type=int, default=DEFAULT_EXON_FLANK)
    ap.add_argument(
        "--gene-calls",
        default=None,
        help="path to a gene_calls.tsv-shaped table to anchor "
        "on (default: denovo_annotation/results/gene_calls.tsv under the data root)",
    )
    ap.add_argument(
        "--lineage",
        default="auto",
        choices=lin.CHOICES,
        help="exon-template lineage: auto (default) takes each species' from editing's lineage.tsv; "
        "or force one for all",
    )
    ap.add_argument(
        "--trans-junction-penalty",
        type=float,
        default=DEFAULT_TRANS_JUNCTION_PENALTY,
        help="cost of a junction that comes out trans, times the share of the references with it cis "
        "(default: %(default)s; 0: none)",
    )
    ap.add_argument(
        "--force",
        action="store_true",
        help="accepted for CLI consistency; transsplice "
        "always does a full recompute over the manifest (no incremental skip yet)",
    )
    args = ap.parse_args(argv)
    root = Path(os.environ.get("PLANT_ORGANELLE_DATA_ROOT") or os.getcwd())
    try:
        reconstruct(
            root,
            gene_calls=Path(args.gene_calls) if args.gene_calls else None,
            species=sd.load_species_list(Path(args.species_list)) if args.species_list else None,
            threads=args.threads,
            merge_distance=args.merge_distance,
            junction_distance_threshold=args.junction_distance_threshold,
            exon_flank=args.exon_flank,
            lineage=args.lineage,
            trans_junction_penalty=args.trans_junction_penalty,
        )
    except StageError as e:
        log.error(e)
        return 1
    return 0
