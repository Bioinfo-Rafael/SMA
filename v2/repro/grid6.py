"""Additional sensitivity grid on the frozen second-stage cells and genes."""

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from first6 import D, T, graph, leiden, norm
import alt_train

a = ad.read_h5ad(D / "selected.h5ad")
genes = (T / "second.genes").read_text().splitlines()
b = norm(a)[:, genes].copy()
ref = pd.read_csv(D / "second_labels.csv.gz", index_col=0)
assert a.obs_names.equals(ref.index)
labs = {}
for method in ("pca", "scaled", "scvi"):
    if method != "scvi":
        y = b.copy()
        if method == "scaled":
            sc.pp.scale(y, max_value=10)
        sc.pp.pca(y, n_comps=50, random_state=0, svd_solver="arpack")
    for dim in (30, 20, 50):
        if method == "scvi":
            if dim == 30:
                path = alt_train.D / "second6/ref_0_30.npz"
            else:
                alt_train.train("grid6", 0, 1, [("dim", 0, dim, a[:, genes].copy())])
                path = alt_train.D / f"grid6/dim_0_{dim}.npz"
            with np.load(path) as fit:
                assert np.array_equal(fit["idx"], a.obs_names)
                coords = fit["z"]
        else:
            coords = y.obsm["X_pca"][:, :dim].copy()
        c = ad.AnnData(obs=pd.DataFrame(index=a.obs_names))
        c.obsm["X_pca"] = coords
        for k in (5, 15, 20):
            graph(c, dim, k, 0)
            for res in (0.5, 1.0, 1.5):
                g = leiden(c, res, 0)
                if dim == 30 and k == 15 and res == 1 and method != "scaled":
                    assert np.array_equal(g, ref[f"{method}_0_15_1"])
                labs[f"{method}_{dim}_{k}_{res}"] = g
        print(method, dim)
pd.DataFrame(labs, index=a.obs_names).to_csv(D / "grid6.csv.gz", index_label="uid")
