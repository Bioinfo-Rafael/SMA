"""Same two embeddings and ID checks in each of the four inclusion rules."""

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from first6 import graph, leiden
from fit7 import D, T, design, meta, norm
from scipy.sparse.csgraph import connected_components


def embed(x, tag, method, seed):
    if method == "pca":
        sc.pp.pca(x, n_comps=50, random_state=0, svd_solver="arpack")
        return x.obsm["X_pca"][:, :30].copy()
    path = D / tag / f"ref_{seed}_30.npz"
    with np.load(path) as fit:
        assert np.array_equal(fit["idx"], x.obs_names)
        assert np.isfinite(fit["elbo"]).all() and len(fit["elbo"]) == 100
        return fit["z"]


def main(tag, method):
    raw = ad.read_h5ad(D / "raw.h5ad")
    x = ad.read_h5ad(D / f"{tag}.h5ad")
    y = norm(raw[x.obs_names].copy())[:, x.var_names].copy()
    cols = {}
    rank = pd.read_csv(T / f"{tag}_genes.csv").gene[:30]
    assert y.obs_names.equals(meta.index[~meta.source.isin(design[tag])])
    if method == "pca":
        y[:, rank].to_df().to_csv(T / f"{tag}_top30.csv.gz", index_label="uid")
    for seed in range(1 if method == "pca" else 5):
        coord = embed(y, tag, method, seed)
        c = ad.AnnData(obs=pd.DataFrame(index=y.obs_names))
        c.obsm["X_pca"] = coord
        for k in [15, 10, 20]:
            graph(c, 30, k, 0)
            for res in [1.0, 0.7, 1.3]:
                if seed == 0:
                    for ls in range(5):
                        cols[f"s{ls}_k{k}_r{res}"] = leiden(c, res, ls)
                if method == "scvi":
                    cols[f"t{seed}_k{k}_r{res}"] = leiden(c, res, seed)
            if seed == 0 and k == 15:
                sc.tl.umap(
                    c, min_dist=0.5, spread=1, random_state=0, init_pos="spectral"
                )
                cc, idx = connected_components(c.obsp["connectivities"], directed=False)
                xy = c.obsm["X_umap"]
                assert np.isfinite(xy).all()
                pd.DataFrame(
                    {
                        "u": xy[:, 0],
                        "v": xy[:, 1],
                        "component": idx,
                        "cluster": cols["s0_k15_r1.0"],
                    },
                    index=y.obs_names,
                ).to_csv(T / f"{tag}_{method}_map.csv.gz", index_label="uid")
                print(tag, method, cc, np.bincount(idx))
    lab = pd.DataFrame(cols, index=y.obs_names)
    if method == "scvi":
        for k in (15, 10, 20):
            for res in (1.0, 0.7, 1.3):
                assert lab[f"s0_k{k}_r{res}"].equals(lab[f"t0_k{k}_r{res}"])
    lab.to_csv(T / f"{tag}_{method}_labels.csv.gz", index_label="uid")


if __name__ == "__main__":
    for t in sys.argv[2:] or design:
        main(t, sys.argv[1])
