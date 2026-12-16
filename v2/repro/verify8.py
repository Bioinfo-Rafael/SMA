"""Verify saved report 8 results using report 7 IDs, independently of the raw counts."""

from pathlib import Path

import numpy as np
import pandas as pd

T = Path(__file__).resolve().parent / "tables/eight"
S = T.parent / "seven"
cells = pd.read_csv(T / "cells.csv.gz", index_col="uid")
assert len(cells) == 4087 and cells.index.is_unique
assert cells.group.value_counts().to_dict() == {"SMA": 2467, "Con": 1620}
pairs = pd.read_csv(T / "pairs.csv")
cross = pd.read_csv(S / "neither_pca_by_scvi.csv", index_col=0)
dg = pd.read_csv(T / "top15.csv")
expr = pd.read_csv(T / "expression.csv.gz")
assert len(dg) == 405 and len(pairs) == 157
assert (dg["mean"] > dg.other_mean).all() and (dg.z > 0).all()
assert expr.pct.between(0, 100).all() and expr.other_pct.between(0, 100).all()
assert not expr.duplicated(["method", "cluster", "gene"]).any()
assert np.isfinite(expr.select_dtypes(include="number")).all(axis=None)
for key, df in dg.groupby(["method", "cluster"]):
    assert df["rank"].tolist() == list(range(1, 16)) and df.gene.nunique() == 15
    assert df.z.is_monotonic_decreasing
    if key[1] != "side":
        assert (T / f"figures/{key[0]}_de_{int(key[1]):02}.png").is_file()
for method in ("pca", "scvi"):
    m = pd.read_csv(S / f"neither_{method}_map.csv.gz", index_col="uid")
    assert m.cluster.equals(cells[method])
    for r in pd.read_csv(S / f"neither_{method}_composition.csv").itertuples():
        subset = cells[cells[method] == r.cluster]
        assert len(subset) == r.n and subset.group.eq("SMA").sum() == r.sma
        assert subset.group.eq("Con").sum() == r.control
for r in pairs.itertuples():

    def flags(name, c):
        return cells[name + "_side"] if c == "side" else cells[name].eq(int(c))

    x, y = flags("pca", r.pca), flags("scvi", r.scvi)
    assert (x & y).sum() == r.shared and np.isclose(
        (x & y).sum() / (x | y).sum(), r.jaccard
    )
    if r.pca != "side":
        assert cross.loc[int(r.pca), r.scvi] == r.shared
    a = dg[(dg.method == "pca") & (dg.cluster == r.pca)]
    b = dg[(dg.method == "scvi") & (dg.cluster == r.scvi)]
    assert len(set(a.gene) & set(b.gene)) == r.top15_shared
print("Verified 4087 IDs, 25 clusters, 405 ranks and 157 pairwise comparisons.")
