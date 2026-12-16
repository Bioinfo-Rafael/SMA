"""Compare the frozen 04d axes and scale convention with the v3 first stage.

This is a joint input sensitivity, not a way to identify a unique cause. Compute
marker scores on full per-GSE axes because 04d drops 21 of the requested genes.
"""

import anndata as ad
import pandas as pd
import scanpy as sc

from audit_inputs import require
from embed import harmony
from features import normalize, select_hvg
from graph import neighbors, weights, igraph_from_weights, leiden
from prepare import standardize_genes
from select_cells import selection
from settings import CORTEX, DATA, FIRST, PANELS, RUN, STUDIES, save


def compare():
    a = ad.read_h5ad(DATA / "merged_h5ad/merged_qc_original_scale_inner.h5ad")
    obs = a.obs[["source_accession"]].rename(columns={"source_accession": "gse"})
    obs["gse"] = obs.gse.astype(str)
    a.obs = obs
    blocks = []
    for gse in STUDIES:
        ids = obs.index[obs.gse == gse]
        path = next((DATA / "curated_h5ad").glob(gse + "_*.h5ad"))
        full = ad.read_h5ad(path)[ids].copy()
        standardize_genes(full, gse)
        if gse != CORTEX:
            normalize(full)
        for name in FIRST:
            sc.tl.score_genes(
                full,
                full.var_names.intersection(PANELS[name]),
                score_name=name,
                random_state=0,
                use_raw=False,
            )
            scores = full.obs[name]
            obs.loc[ids, "Z_" + name] = (scores - scores.mean()) / scores.std(ddof=0)
        del full
        part = a[ids].copy()
        if gse != CORTEX:
            normalize(part)
        blocks.append(part)
    archived = ad.concat(blocks)
    require(archived.shape == (277279, 8863), "04d")
    y = select_hvg(archived, "archived", logged=True)
    sc.pp.pca(y, n_comps=30, svd_solver="arpack", random_state=0)
    z = harmony(y.obsm["X_pca"], y.obs)
    idx, d = neighbors(z, 15)
    lab = leiden(igraph_from_weights(weights(idx, d, 15)), 3.0, 0)
    scores = selection(obs.loc[y.obs_names], lab)
    save(scores, "archive_selection")
    new = pd.read_pickle(RUN / "first.pkl")
    table = obs[["gse"]].copy()
    table["archive"] = pd.Series(scores.selected.to_numpy()[lab], index=y.obs_names)
    table = table.join(new[["gse", "selected"]].rename(columns={"gse": "study"}), how="outer")
    table["shared"] = table.selected.notna() & table.archive.notna()
    table["both"] = table.selected.eq(True) & table.archive.eq(True)
    table["old_common"] = table.shared & table.archive.eq(True)
    table["new_common"] = table.shared & table.selected.eq(True)
    result = table.groupby(table.gse.fillna(table.study))[
        ["archive", "selected", "shared", "both", "old_common", "new_common"]
    ].sum()
    save(result, "archive")
    print(result.to_string())


if __name__ == "__main__":
    compare()
