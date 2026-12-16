"""Regression and failure checks for report 1. No h5ad or network access required."""

import gzip
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from check_counts import check_cortex_counts

HERE = Path(__file__).resolve().parent
TABLES = HERE / "tables"


class ReviewTables(unittest.TestCase):
    def test_retention(self):
        qc = pd.read_csv(TABLES / "qc.csv", index_col="gse")
        self.assertEqual(len(qc), 11)
        self.assertEqual(qc.input_rows.sum(), 2_187_697)
        self.assertEqual(qc.stage1_cells.sum(), 277_375)
        self.assertEqual(qc.final_cells.sum(), 277_279)
        self.assertTrue((qc.input_rows - qc.excluded_stage1 == qc.stage1_cells).all())
        self.assertTrue((qc.stage1_cells - qc.excluded_04d == qc.final_cells).all())
        raw = qc.query("state == 'raw_count_like'")
        self.assertEqual(
            (len(raw), raw.final_cells.sum(), raw.fractional_entries.sum()), (9, 255_378, 0)
        )
        matrices = pd.read_csv(TABLES / "matrices.csv", index_col="gse")
        self.assertTrue(matrices.cells.equals(qc.final_cells))
        self.assertTrue(matrices.drop(columns="cells").all().all())

    def test_sample_keys_and_accessions(self):
        keys = ["source_accession", "sample"]
        samples = pd.read_csv(TABLES / "samples.csv")
        design = pd.read_csv(HERE / "sample_design.csv")
        joined = samples.merge(design, on=keys, how="outer", validate="one_to_one", indicator=True)
        self.assertTrue(joined["_merge"].eq("both").all())
        qc = pd.read_csv(TABLES / "qc.csv", index_col="gse")
        self.assertTrue(samples.groupby("source_accession").cells.sum().equals(qc.final_cells))
        geo = pd.read_csv(TABLES / "accessions.csv")
        self.assertEqual(len(geo), 436)
        for name in ["gsm", "biosample", "sra_experiment"]:
            self.assertTrue(geo[name].is_unique)
        self.assertTrue(geo.species.eq("Mus musculus").all())
        lookup = geo.set_index("gsm").gse
        known = joined.dropna(subset=["gsm"])
        self.assertTrue(known.gsm.map(lookup).equals(known.source_accession))
        sod1 = joined.genotype.str.startswith("SOD1-G93A")
        self.assertEqual(joined.loc[sod1 & joined.Condition.eq("WT"), "cells"].sum(), 33_412)

    def test_missing_is_not_zero(self):
        marker = pd.read_csv(TABLES / "markers.csv").drop_duplicates("gene").set_index("gene")
        in_all = marker.filter(regex="^GSE").eq("present").all(axis=1)
        self.assertTrue(in_all.equals(marker.inner))
        self.assertEqual((len(marker), marker.inner.sum()), (61, 40))
        self.assertEqual(marker.loc["Cxcl2", "GSE242939"], "filtered")
        self.assertEqual(marker.loc["Clec7a", "GSE208629"], "absent")
        self.assertEqual(marker.loc["P2ry12", "GSE167331"], "filtered")

    def test_old_references(self):
        refs = pd.read_csv(TABLES / "history.csv", index_col="reference")
        self.assertEqual(refs.loc["local06_7", "final_04d"], 98)
        self.assertEqual(refs.loc["local06_7", "remote06_6"], 95)
        self.assertEqual(refs.loc["report8_all", "final_04d"], 4087)
        lost = pd.read_csv(TABLES / "qc_difference.csv")
        self.assertEqual(
            len(lost), refs.loc["report6_qc", "cells"] - refs.loc["report6_qc", "final_04d"]
        )
        self.assertTrue((lost.n_genes_by_counts > 7000).all())


class CortexInput(unittest.TestCase):
    def test_bad_count_and_mismatched_id_stop_the_audit(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp) / "raw/GSE206330"
            directory.mkdir(parents=True)
            pd.DataFrame({"id": ["AA-1M_CTRL"], "x": [1]}).to_csv(
                directory / "GSE206330_processed_SoupX_corrected_metadata.csv.gz", index=False
            )
            for header, value in [
                ("AA.1M_CTRL", "0.5"),
                ("BB.1M_CTRL", "1"),
                ("AA.1M_CTRL", "-1"),
            ]:
                with gzip.open(directory / "GSE206330_preprocessed_data.txt.gz", "wt") as stream:
                    stream.write(f'"{header}"\n"gene" {value}\n')
                with self.assertRaises(ValueError):
                    check_cortex_counts(Path(tmp), pd.Index(["AA-1M_CTRL"]))


if __name__ == "__main__":
    unittest.main()
