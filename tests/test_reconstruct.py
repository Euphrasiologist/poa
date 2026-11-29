"""trans_splicing.reconstruct's manifest: which exon templates each species'
fragments are scanned against; and the templates' junctions.tsv, which says
how often the references join each pair of exons cis.

    python3 -m unittest tests.test_reconstruct
"""

from __future__ import annotations

import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from poa import PIPELINE_DIR  # noqa: E402
from poa.pipeline.common.errors import StageError  # noqa: E402
from poa.pipeline.trans_splicing import exon_profiles as ep  # noqa: E402
from poa.pipeline.trans_splicing import reconstruct as rc  # noqa: E402

REFERENCE = PIPELINE_DIR / "trans_splicing" / "reference"


class Manifest(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root)
        for sp in ("Moss", "Rose"):
            d = self.root / "data" / "mito" / sp
            d.mkdir(parents=True)
            (d / f"{sp}.mito.ctg.fasta").write_text(">c1\nACGT\n")
        rows = [(sp, "mito", g, "c1", 1, 100, "+") for sp in ("Moss", "Rose") for g in ("nad1", "rps10", "cox1")]
        rows.append(("Ghost", "mito", "nad1", "c1", 1, 100, "+"))  # no assembly: skipped
        self.calls = pd.DataFrame(rows, columns=["species", "organelle", "gene", "contig_id", "start", "end", "strand"])

    def test_templates_follow_lineage(self):
        rows = rc.build_manifest(self.root, self.calls, None, {"Moss": "moss"}, "angiosperm")
        got = {(r["species"], r["gene"]): r["template_dir"] for r in rows}
        # cox1 isn't a reconstructed gene; moss has no rps10 template
        self.assertEqual(set(got), {("Moss", "nad1"), ("Rose", "nad1"), ("Rose", "rps10")})
        self.assertEqual(got["Moss", "nad1"], str(REFERENCE / "lineages" / "moss" / "profiles" / "nad1"))
        self.assertEqual(got["Rose", "nad1"], str(REFERENCE / "profiles" / "nad1"))

    def test_species_filter_and_forced_lineage(self):
        rows = rc.build_manifest(self.root, self.calls, {"Rose"}, {}, "moss")
        self.assertEqual({(r["species"], r["gene"]) for r in rows}, {("Rose", "nad1")})

    def test_missing_gene_calls(self):
        with self.assertRaises(StageError):
            rc.reconstruct(self.root, gene_calls=self.root / "nope.tsv")


class PlastidTemplate(unittest.TestCase):
    """A short-first-exon plastid gene (petB, petD, rpl16) is reconstructed on
    the shared templates, but a lineage with plastid templates of its own
    keeps it single-exon unless it has its own template for it."""

    shared = {"petB": Path("shared/petB"), "atpF": Path("shared/atpF")}
    own = {"fern": {"atpF": Path("fern/atpF")}, "moss": {"petB": Path("moss/petB")}}

    def test_angiosperm_takes_the_shared_template(self):
        self.assertEqual(rc.plastid_template(self.shared, self.own, "angiosperm", "petB"), Path("shared/petB"))

    def test_own_lineage_without_one_keeps_it_single_exon(self):
        self.assertIsNone(rc.plastid_template(self.shared, self.own, "fern", "petB"))
        # (other genes still fall back to the shared set)
        self.assertEqual(rc.plastid_template(self.shared, self.own, "horsetail", "atpF"), Path("shared/atpF"))

    def test_own_template_wins(self):
        self.assertEqual(rc.plastid_template(self.shared, self.own, "moss", "petB"), Path("moss/petB"))
        self.assertEqual(rc.plastid_template(self.shared, self.own, "fern", "atpF"), Path("fern/atpF"))

    def test_the_three_are_spliced(self):
        from poa.pipeline.trans_splicing.reference_genes import PLASTID_SHORT_FIRST_EXON, PLASTID_SPLICED

        self.assertEqual(PLASTID_SHORT_FIRST_EXON, ["petB", "petD", "rpl16"])
        self.assertTrue(set(PLASTID_SHORT_FIRST_EXON) <= set(PLASTID_SPLICED))


class JunctionPriors(unittest.TestCase):
    def test_counted_over_references_with_the_templates_exon_count(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp)
        head = "accession\tgene\tlocus_tag\texon_num\tn_exons\tstart\tend\tstrand\tjunction_to_next\tgap_bp\tnotes\n"
        rows = [
            ("A", "clpP", "a1", 1, 3, "cis"), ("A", "clpP", "a1", 2, 3, "cis"), ("A", "clpP", "a1", 3, 3, "none"),
            ("B", "clpP", "b1", 1, 3, "trans"), ("B", "clpP", "b1", 2, 3, "cis"), ("B", "clpP", "b1", 3, 3, "none"),
            ("C", "clpP", "c1", 1, 1, "none"),  # no introns: numbered otherwise, left out
            ("D", "clpP", "d1", 1, 3, "trans"), ("D", "clpP", "d1", 2, 3, "trans"),  # held out
            ("A", "rps12", "a2", 1, 3, "trans"),  # another gene
        ]  # fmt: skip
        text = head + "".join(f"{a}\t{g}\t{t}\t{n}\t{k}\t1\t2\t+\t{j}\t0\tok\n" for a, g, t, n, k, j in rows)
        text += "E\tclpP\te1\t1\t3\t1\t2\t+\ttrans\t0\tUNRESOLVED\n"
        (tmp / "junctions.tsv").write_text(text)
        self.assertEqual(ep.junction_counts("clpP", 3, tmp / "junctions.tsv", ("D",)), {1: (1, 1), 2: (2, 0)})

    def test_bundled_templates_know_which_junctions_are_trans(self):
        def shares(d: Path) -> dict[int, float]:
            t = pd.read_csv(d / ep.JUNCTIONS_NAME, sep="\t")
            return {r.exon: r.n_cis / (r.n_cis + r.n_trans) for r in t.itertuples()}

        rps12 = shares(REFERENCE / "plastid" / "profiles" / "rps12")
        self.assertEqual((rps12[1], rps12[2]), (0.0, 1.0))
        self.assertEqual(set(shares(REFERENCE / "plastid" / "profiles" / "clpP").values()), {1.0})
        nad5 = shares(REFERENCE / "profiles" / "nad5")
        self.assertEqual((nad5[1], nad5[2], nad5[3], nad5[4]), (1.0, 0.0, 0.0, 1.0))
        # one row per junction, for every template that has the file
        for f in REFERENCE.rglob(ep.JUNCTIONS_NAME):
            if f.parent.parent.name != "profiles":
                continue  # raw/ tables
            n = max(int(p.stem[4:]) for p in f.parent.glob("exon*.pssm"))
            self.assertEqual(list(pd.read_csv(f, sep="\t").exon), list(range(1, n)), f)


if __name__ == "__main__":
    unittest.main()


class TruncatedForms(unittest.TestCase):
    """reconstruct.truncated_forms: eudicot mito rpl2, read past its stop
    through a frame change, taken in one reading frame when that gene is
    complete with a short exon 2."""

    @staticmethod
    def tables(rows_by_name):
        cols = {
            "reconstructed_genes": ["species", "organelle", "gene", "complete", "protein"],
            "reconstructed_exons": ["species", "organelle", "gene", "slot", "contig", "start", "end", "strand"],
            "reconstructed_junctions": ["species", "organelle", "gene", "from_slot", "to_slot", "kind"],
            "reconstructed_edits": ["species", "organelle", "gene", "slot", "genomic_pos"],
            "reconstructed_frameshifts": ["species", "organelle", "gene", "slot", "start", "end", "n_bases"],
        }
        return {n: pd.DataFrame(rows_by_name.get(n, []), columns=c, dtype=str) for n, c in cols.items()}

    def setUp(self):
        gene = lambda sp, g="rpl2", o="mito": dict(species=sp, organelle=o, gene=g, complete="true", protein="M" * 390)  # noqa: E731
        exon = lambda sp, slot, a, b, g="rpl2": dict(species=sp, organelle="mito", gene=g, slot=str(slot), contig="c", start=str(a), end=str(b), strand="+")  # noqa: E731
        self.first = self.tables({
            "reconstructed_genes": [gene("eudicot"), gene("long_in_frame"), gene("monocot"), gene("eudicot", "nad7")],
            "reconstructed_exons": [exon("eudicot", 1, 0, 900), exon("eudicot", 2, 1900, 2202), exon("long_in_frame", 2, 1900, 2500),
                                    exon("monocot", 2, 1900, 2600), exon("eudicot", 2, 5000, 5300, "nad7")],
            "reconstructed_frameshifts": [dict(species="eudicot", organelle="mito", gene="rpl2", slot="2", start="2100", end="2101", n_bases="1"),
                                          dict(species="long_in_frame", organelle="mito", gene="rpl2", slot="2", start="2100", end="2101", n_bases="1"),
                                          dict(species="eudicot", organelle="mito", gene="nad7", slot="2", start="5100", end="5101", n_bases="1")],
        })
        self.calls = []

        def run_batch(key, rows, tag, in_frame=False):
            self.calls.append((sorted({r["species"] for r in rows}), in_frame))
            return self.tables({
                "reconstructed_genes": [dict(gene("eudicot"), protein="M" * 336), dict(gene("long_in_frame"), protein="M" * 480)],
                "reconstructed_exons": [exon("eudicot", 1, 0, 900), exon("eudicot", 2, 1900, 2032), exon("long_in_frame", 2, 1900, 2335)],
            })

        self.run_batch = run_batch
        manifest = lambda sp, g="rpl2": dict(species=sp, organelle="mito", gene=g)  # noqa: E731
        self.order = [((None, None, None, None, False), [manifest("eudicot"), manifest("long_in_frame"), manifest("monocot"), manifest("eudicot", "nad7")])]

    def test_the_short_form_replaces_the_frame_change(self):
        n = rc.truncated_forms(self.first, self.order, self.run_batch)
        self.assertEqual(n, 1)
        # only the genes with a frame change in rpl2 exon 2 are run again, in one frame
        self.assertEqual(self.calls, [(["eudicot", "long_in_frame"], True)])
        g = self.first["reconstructed_genes"].set_index(["species", "gene"])
        self.assertEqual(len(g.loc[("eudicot", "rpl2"), "protein"]), 336)
        self.assertEqual(len(g.loc[("long_in_frame", "rpl2"), "protein"]), 390)  # exon 2 435 bp in frame: kept
        e = self.first["reconstructed_exons"]
        self.assertEqual(e[(e.species == "eudicot") & (e.gene == "rpl2") & (e.slot == "2")].end.tolist(), ["2032"])
        f = self.first["reconstructed_frameshifts"]
        self.assertEqual(sorted(zip(f.species, f.gene)), [("eudicot", "nad7"), ("long_in_frame", "rpl2")])

    def test_nothing_to_do_without_a_frame_change_there(self):
        self.first["reconstructed_frameshifts"] = self.first["reconstructed_frameshifts"].iloc[2:]
        self.assertEqual(rc.truncated_forms(self.first, self.order, self.run_batch), 0)
        self.assertEqual(self.calls, [])
