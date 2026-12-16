"""Recreate the fixed first pass, then refit each candidate set from raw counts."""

import sys

import anndata as ad
import numpy as np
import pandas as pd
from first6 import features, norm
from prepare import HERE, OUT, read

D = OUT / "seven"
D.mkdir(parents=True, exist_ok=True)
T = HERE / "tables/seven"
T.mkdir(parents=True, exist_ok=True)
S = HERE / "tables/first6"
meta = pd.read_csv(S / "selected.csv", index_col="uid")
design = {"all": [], "no18": [18], "no41": [41], "neither": [18, 41]}


def prepare():
    audit = pd.read_csv(HERE / "frozen6/audit.csv.gz", index_col="uid")
    pieces = []
    for r in (
        pd.read_csv(HERE / "samples.csv", dtype=str)
        .query("study=='GSE208629'")
        .itertuples()
    ):
        a, _ = read(r)
        assert np.array_equal(a.X.sum(1).A1, audit.loc[a.obs_names].total_counts)
        pieces.append(a[a.obs_names.isin(meta.index)].copy())
    assert pieces[0].var_names.equals(pieces[1].var_names)
    a = ad.concat(pieces)[meta.index].copy()
    a.obs = pd.DataFrame(index=meta.index.values)
    assert a.shape == (4477, 32285)
    a.write_h5ad(D / "raw.h5ad")
    for tag, drop in design.items():
        x = a[~meta.source.isin(drop).values].copy()
        y = hvg(x)
        rank = y.var.dispersions_norm.sort_values(ascending=False, kind="stable")
        rank.to_csv(T / f"{tag}_genes.csv", index_label="gene")
        if tag == "all":
            assert y.var_names.tolist() == (S / "second.genes").read_text().splitlines()
        print(tag, x.shape, y.shape)
        x[:, y.var_names].copy().write_h5ad(D / f"{tag}.h5ad")


def hvg(x):
    y = features(norm(x))
    if y.n_vars > 2000:
        names = y.var.dispersions_norm.nlargest(2000, keep="first").index
        y = y[:, y.var_names.isin(names)].copy()
    assert y.n_vars == 2000
    return y


def fit(tag):
    import alt_train

    alt_train.D = D

    def inputs():
        for seed in range(5):
            x = ad.read_h5ad(D / f"{tag}.h5ad")
            yield "ref", seed, 30, x

    alt_train.train(tag, 0, 1, inputs())


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare()
    else:
        fit(sys.argv[1])
