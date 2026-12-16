"""Verify the published tables and image links without re-running GPU workflows."""

import re
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "outputs/tables"


def read(name, index=0):
    return pd.read_csv(DATA / (name + ".csv"), index_col=index)


class PublishedResults(unittest.TestCase):
    def test_studies_and_qc(self):
        qc = read("qc")
        samples = read("samples")
        self.assertEqual(len(samples), 67)
        np.testing.assert_array_equal(qc.old - qc.lost + qc.added, qc.final)
        np.testing.assert_array_equal(qc.qc - qc.doublets, qc.final)
        np.testing.assert_array_equal(
            qc.final, samples["pass"].groupby(samples.index.str.split("/").str[0]).sum()
        )
        self.assertEqual((qc.final.sum(), qc.doublets.sum()), (257219, 8329))
        design = pd.read_csv(ROOT / "markers.csv")
        genes = {g.upper() for line in design.genes for g in line.split()}
        cover = read("coverage").loc[sorted(genes)]
        self.assertEqual(cover.index[cover.min(axis=1) == 0].tolist(), ["CLEC7A"])
        by = read("by_condition", None)
        self.assertFalse((by.state.str.startswith("count9_") & by.gse.eq("GSE295514")).any())
        self.assertTrue((by.positive <= by.den).all())

    def test_first_selection(self):
        scores = read("selection")
        sets = scores[["Microglia", "Identity", "Macrophage", "Peripheral"]]
        selected = sets.ge(1).sum(axis=1).ge(2) | sets.ge(2).any(axis=1)
        self.assertTrue(selected.equals(scores.selected))
        self.assertEqual(
            (len(scores), selected.sum(), scores.loc[selected, "n"].sum()), (84, 19, 71080)
        )
        self.assertEqual(scores.n.sum(), read("qc").final.sum())
        self.assertEqual(scores.loc[selected, ["SMA", "Con"]].sum().tolist(), [2477, 1810])
        self.assertEqual(read("first_yield").selected.sum(), 71080)
        first = set(read("hvg_first").index)
        for scope, overlap in [("all11", 974), ("count10", 987), ("count9", 908)]:
            new = set(read("hvg_" + scope).index)
            self.assertEqual((len(new), len(new & first)), (2000, overlap))
            self.assertEqual(read("shape_" + scope, None).zero_hvg.item(), 0)

    def test_all_partitions_and_denominators(self):
        models = read("analysis")
        self.assertEqual((len(models), models.clusters.sum(), models.priority.sum()), (8, 144, 5))
        for tag, row in models.iterrows():
            with self.subTest(tag=tag):
                self.assertNotEqual(tag, "all11_scvi")
                s = read("stability_" + tag)
                self.assertEqual((len(s), s.n.sum()), (row.clusters, row.cells))
                self.assertEqual((s.SMA.sum(), s.Con.sum()), (2477, 1810))
                ratio = (s.SMA / 2477) / (s.Con / 1810).replace(0, np.nan)
                np.testing.assert_allclose(s.ratio, ratio, rtol=1e-6, equal_nan=True)
                self.assertTrue((s.J60[s.priority] == 44).all())
                for field in ["sample_id", "group", "gse"]:
                    cross = read(tag + "_by_" + field)
                    np.testing.assert_array_equal(cross.sum(axis=1), s.n)
                    within = read(tag + "_within_" + field)
                    np.testing.assert_allclose(within.sum(axis=0), 1, atol=2e-6)
                block = read("trials_" + tag, None)
                self.assertTrue(block.groupby("cluster").run.nunique().eq(44).all())
                self.assertTrue(block.jaccard.between(0, 1).all())
                self.assertEqual(len(read("agreement_" + tag, None)), 44 * len(s))
                markers = read("top100_" + tag, None)
                self.assertTrue(markers.groupby("cluster").gene.nunique().eq(100).all())
                self.assertEqual(len(markers), 100 * len(s))
        ranks = read("rank_validation", None)
        self.assertEqual(len(ranks), 144)
        for k in (15, 50, 100):
            self.assertTrue(ranks[f"shared_{k}"].eq(k).all())

    def test_coexpression_and_tracking(self):
        f = read("frequencies", None)
        tri = f.query("subset=='noncycling' and adjust=='raw' and state=='triple'").iloc[0]
        self.assertEqual(
            (tri.SMA_n, tri.SMA_total, tri.Con_n, tri.Con_total), (246, 1892, 135, 1309)
        )
        self.assertAlmostEqual(tri.ratio, (246 / 1892) / (135 / 1309), places=5)
        strata = read("xist", None).groupby("group")[["triple", "n"]].sum()
        self.assertEqual(strata.loc["SMA"].tolist(), [246, 1892])
        self.assertEqual(strata.loc["Con"].tolist(), [135, 1309])
        self.assertEqual(read("history").loc["local06_7"].tolist(), [98, 95, 93, 17])
        self.assertEqual(read("history_count9_harmony").loc[4, "report9_pca5_scvi7"], 128)
        self.assertEqual(read("history_count9_scvi").report9_pca5_scvi7.sum(), 128)

    def test_catalog(self):
        path = ROOT / "outputs/README.md"
        for link in re.findall(r"\]\(([^)]+)\)", path.read_text()):
            self.assertTrue((path.parent / link).is_file(), link)


if __name__ == "__main__":
    unittest.main()
