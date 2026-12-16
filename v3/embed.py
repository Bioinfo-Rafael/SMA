"""PCA and Harmony on the same log-HVG matrix. Keep scVI input separate."""

import harmonypy as hm
import numpy as np
import pandas as pd
import scanpy as sc
from audit_inputs import require
from features import select_hvg, shared_counts
from settings import DIMS, RUN, SCOPES, SEED, STUDIES, TPM, save


def linear(y, tag, dims=DIMS):
    sc.pp.pca(y, n_comps=50, random_state=SEED, svd_solver="arpack")
    pca = np.ascontiguousarray(y.obsm["X_pca"][:, :dims])
    np.save(RUN / f"{tag}_pc50.npy", y.obsm["X_pca"])
    print(tag, "PCA", pca.shape)
    adjusted = harmony(pca, y.obs)
    np.savez(
        RUN / f"{tag}_linear.npz",
        pca=pca,
        harmony=adjusted,
        ids=np.asarray(y.obs_names, dtype=str),
    )


def harmony(pca, obs):
    fit = hm.run_harmony(
        pca.copy(), obs, ["gse"], random_state=SEED, ncores=4, max_iter_harmony=10, verbose=False
    )
    adjusted = np.asarray(fit.Z_corr, dtype=np.float32)
    require(adjusted.shape == pca.shape and np.isfinite(adjusted).all(), "Harmony orientation")
    return adjusted


def prepare_embed(obs, studies, tag, *, counts=False, n=2000):
    x = shared_counts(obs, studies)
    y = select_hvg(x, tag, n)
    save(
        pd.DataFrame(
            [
                {
                    "cells": len(obs),
                    "genes": x.n_vars,
                    "hvg": y.n_vars,
                    "zero_hvg": (y.X.getnnz(axis=1) == 0).sum(),
                    "studies": len(studies),
                }
            ]
        ),
        "shape_" + tag,
        False,
    )
    if counts:
        require(TPM not in studies, "TPM excluded")
        subset = x[:, y.var_names].copy()
        require((subset.X.data % 1 == 0).all() and subset.X.min() >= 0, "scVI counts")
        subset.obs = subset.obs[["gse"]].copy()
        subset.write_h5ad(RUN / f"{tag}_counts.h5ad")
    del x
    linear(y, tag)


if __name__ == "__main__":
    import sys

    mode = sys.argv[1]
    obs = pd.read_pickle(RUN / "cells.pkl")
    if mode == "first":
        prepare_embed(obs, STUDIES, mode)
    else:
        selected = pd.read_pickle(RUN / "first.pkl")
        studies = SCOPES[mode]
        mask = selected.selected & selected.gse.isin(studies)
        prepare_embed(obs.loc[mask], studies, mode, counts=TPM not in studies)
