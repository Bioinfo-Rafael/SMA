"""Rebuild the reference graphs, verify labels, and save UMAPs and plot inputs."""

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from first6 import D, T, graph, leiden, norm, features, sets, state
from prepare import read, OUT, HERE

V = D / "maps"
V.mkdir(exist_ok=True)


def labels(name):
    return pd.read_csv(D / f"{name}_labels.csv.gz", index_col="uid")


def project(name, coords, ref, res):
    y = ad.AnnData(obs=pd.DataFrame(index=ref.index))
    y.obsm["X_pca"] = coords
    graph(y, 30, 15, 0)
    got = leiden(y, res, 0)
    assert np.array_equal(got, ref), name
    print(name, "exact labels", len(got))
    sc.tl.umap(
        y, min_dist=0.5, spread=1.0, random_state=0, n_components=2, init_pos="spectral"
    )
    xy = y.obsm["X_umap"]
    assert np.isfinite(xy).all()
    pd.DataFrame(dict(cluster=got, u=xy[:, 0], v=xy[:, 1]), index=ref.index).to_csv(
        V / f"{name}.csv.gz", index_label="uid"
    )


def main():
    ref = labels("first").r3s0
    parts = []
    for r in (
        pd.read_csv(HERE / "samples.csv", dtype=str)
        .query("study=='GSE208629'")
        .itertuples()
    ):
        a, _ = read(r)
        parts.append(a[a.obs_names.isin(ref.index)].copy())
    raw = ad.concat(parts)
    assert raw.obs_names.equals(ref.index)
    first = norm(raw)
    genes = list(dict.fromkeys(sum(sets.values(), []) + sum(state.values(), [])))
    first[:, genes].to_df().to_csv(V / "markers.csv.gz", index_label="uid")
    y = first[:, (T / "first.genes").read_text().splitlines()].copy()
    sc.pp.pca(y, n_comps=30, random_state=0, svd_solver="arpack")
    project("first", y.obsm["X_pca"], ref, 3)
    refs = labels("second")
    b = ad.read_h5ad(D / "selected.h5ad")
    assert b.obs_names.equals(refs.index)
    z = features(norm(b))
    assert z.var_names.tolist() == (T / "second.genes").read_text().splitlines()
    z.var.dispersions_norm.sort_values(ascending=False, kind="stable").to_csv(
        V / "hvg_rank.csv", index_label="gene"
    )
    np.savez_compressed(
        V / "expression.npz",
        x=z.X.toarray(),
        genes=np.asarray(z.var_names, dtype=str),
        uid=np.asarray(z.obs_names, dtype=str),
    )
    sc.pp.pca(z, n_comps=50, random_state=0, svd_solver="arpack")
    project("pca", z.obsm["X_pca"][:, :30].copy(), refs.pca_0_15_1, 1)
    with np.load(OUT / "alternatives/second6/ref_0_30.npz") as model:
        assert np.array_equal(model["idx"], refs.index)
        project("scvi", model["z"], refs.scvi_0_15_1, 1)


if __name__ == "__main__":
    main()
