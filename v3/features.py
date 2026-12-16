"""Annotate full matrices; choose HVGs *after* subsetting cells, on shared genes."""

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from audit_inputs import require
from scipy import sparse
from settings import (
    EXCLUDE,
    FIRST,
    FULL,
    GENES,
    N_HVG,
    PANELS,
    RUN,
    SEED,
    STUDIES,
    save,
)


def normalize(a):
    sc.pp.normalize_total(a, target_sum=10000)
    sc.pp.log1p(a)


def annotate(study):
    a = ad.read_h5ad(FULL / f"{study}.h5ad")
    key = a.var_names.intersection(GENES)
    a.obsm["panel"] = a[:, key].to_df().reindex(columns=GENES)
    normalize(a)
    for group in FIRST:
        genes = a.var_names.intersection(PANELS[group])
        require(len(genes) > 0, group)
        sc.tl.score_genes(a, genes, score_name=group, random_state=SEED, use_raw=False)
    info = a.obs.copy()
    info.index.name = "uid"
    info.to_pickle(RUN / f"{study}.pkl")
    a.obsm["panel"].to_pickle(RUN / f"{study}_panel.pkl")
    a.var.assign(gse=study).to_pickle(RUN / f"{study}_var.pkl")
    print(study, a.shape, len(key))


def collect():
    axis = pd.concat([pd.read_pickle(RUN / f"{g}_var.pkl") for g in STUDIES])
    ens = axis.loc[axis.ensembl.str.startswith("ENSMUSG") & ~axis.ambiguous]
    require(ens.groupby(level=0).ensembl.nunique().max() == 1, "Ensembl conflict")
    require(ens.reset_index().groupby("ensembl")["index"].nunique().max() == 1, "Symbol conflict")
    axis.to_csv(RUN / "feature_map.csv.gz", index_label="feature")
    coverage = pd.crosstab(axis.index, axis.gse).reindex(GENES, fill_value=0)
    save(coverage, "coverage")
    info = pd.concat([pd.read_pickle(RUN / f"{s}.pkl") for s in STUDIES])
    counts = pd.concat([pd.read_pickle(RUN / f"{s}_panel.pkl") for s in STUDIES])
    require(info.index.is_unique and counts.index.equals(info.index), "annotated cells")
    counts.to_pickle(RUN / "panel.pkl")
    scores = info[FIRST]
    info[["Z_" + g for g in FIRST]] = scores.groupby(info.gse).transform(
        lambda x: (x - x.mean()) / x.std(ddof=0) if x.std(ddof=0) > 0 else x * np.nan
    )
    info[["global_" + g for g in FIRST]] = (scores - scores.mean()) / scores.std(ddof=0)
    info.to_pickle(RUN / "cells.pkl")
    print("annotated", info.shape, "common panel", coverage.min(axis=1).sum())


def shared_counts(obs, studies, corrected=False):
    """Use all unambiguous shared genes. Preserve original library totals for log1p."""
    features = [pd.read_pickle(RUN / f"{s}_var.pkl").index for s in studies]
    common = pd.Index(sorted(set.intersection(*(set(f) for f in features))))
    matrices, obs_order = [], []
    for study in studies:
        ids = obs.index[obs.gse.eq(study)]
        if not len(ids):
            continue
        path = FULL / f"{study}.h5ad"
        if corrected and study == "GSE206330":
            path = RUN / "corrected.h5ad"
        a = ad.read_h5ad(path)
        block = a[ids, common].X.tocsr()
        matrices.append(block)
        obs_order.extend(ids)
        del a
    idx = pd.Index(obs_order)
    require(idx.equals(obs.index), "Pass cells sorted in study order")
    x = sparse.vstack(matrices, format="csr")
    return ad.AnnData(x, obs=obs.copy(), var=pd.DataFrame(index=common))


def log_expression(x, totals):
    """Scale before the shared-gene restriction, using totals from the full axes."""
    scaled = x.multiply((10000.0 / np.asarray(totals, dtype=np.float32))[:, None]).tocsr()
    return sc.pp.log1p(scaled, copy=False)


def select_hvg(a, tag, n=N_HVG, *, logged=False):
    keep = (
        ~a.var_names.str.startswith(("MT-", "RPS", "RPL", "HBA-", "HBB-"))
        & ~a.var_names.isin(EXCLUDE)
        & (a.X.getnnz(axis=0) >= 5)
    )
    y = a[:, keep].copy()
    if not logged:
        y.X = log_expression(y.X, y.obs.total_counts)
    y.obs["gse"] = y.obs.gse.astype("category").cat.remove_unused_categories()
    sc.pp.highly_variable_genes(y, flavor="seurat", batch_key="gse", n_top_genes=n)
    rank = y.var.sort_values(
        ["highly_variable_nbatches", "dispersions_norm"], ascending=False, kind="stable"
    )
    genes = rank.index[rank.highly_variable]
    require(len(genes) == n, "HVG count")
    save(
        rank.loc[genes, ["highly_variable_nbatches", "dispersions_norm"]].rename_axis("gene"),
        f"hvg_{tag}",
    )
    print(tag, "cells, common, eligible, HVG", a.shape, y.n_vars, len(genes))
    return y[:, genes].copy()


if __name__ == "__main__":
    import sys

    if sys.argv[1] == "collect":
        collect()
    else:
        annotate(sys.argv[1])
