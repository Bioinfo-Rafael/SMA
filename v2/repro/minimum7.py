"""Post hoc sensitivity check on the same 4087 cells. Change only the HVG detection floor."""

import sys

from fit7 import D, T, ad, features, norm, np
from graph7 import design, main

tag = "min1pct"
design[tag] = [18, 41]


def prepare():
    raw = ad.read_h5ad(D / "raw.h5ad")
    x = raw[ad.read_h5ad(D / "neither.h5ad").obs_names].copy()
    y = norm(x)
    n = int(np.ceil(0.01 * x.n_obs))
    assert n == 41
    y = features(y[:, y.X.getnnz(axis=0) >= n].copy())
    rank = y.var.dispersions_norm.sort_values(ascending=False, kind="stable")
    rank = rank.iloc[:2000]
    assert len(rank) == 2000
    rank.to_csv(T / f"{tag}_genes.csv", index_label="gene")
    x[:, x.var_names.isin(rank.index)].copy().write_h5ad(D / f"{tag}.h5ad")


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare()
    elif sys.argv[1] == "graph":
        for method in ["pca", "scvi"]:
            main(tag, method)
    else:
        import alt_train

        alt_train.D = D
        x = ad.read_h5ad(D / f"{tag}.h5ad")
        alt_train.train(tag, 0, 1, [("ref", int(sys.argv[1]), 30, x)])
