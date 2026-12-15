"""Replay notebook 06 from progressively earlier checkpoints. Never overwrite the input."""

from pathlib import Path
import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd
import harmonypy as hm
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits

V2 = Path(__file__).resolve().parents[1]
OUT = V2 / "results/repro"
LEGACY = V2 / "results/microglia_subclustering/adata_microglia_subclustered.h5ad"
MANUAL = (
    V2
    / "results/08_classical_full_inner_microglia_reclustering/04_microglia_reclustering/microglia_classical_reclustered.h5ad"
)


def reads():
    a = ad.read_h5ad(LEGACY)
    assert a.obs.cell_uid.is_unique and a.n_obs == 66850
    assert (a.obs.microglia_leiden_r05 == "7").sum() == 98
    return a


def harmony(a, key):
    pcs = a.obsm["X_pca"]
    h = hm.run_harmony(
        data_mat=pcs,
        meta_data=a.obs[[key]].astype(str),
        vars_use=[key],
        max_iter_harmony=10,
        random_state=0,
        verbose=False,
    ).Z_corr
    if h.shape != pcs.shape:
        h = h.T
    assert h.shape == pcs.shape
    a.obsm["X_pca_harmony"] = np.ascontiguousarray(h)


def leiden(a, res=0.5, seed=0):
    sc.tl.leiden(
        a,
        resolution=res,
        key_added="replay",
        flavor="igraph",
        n_iterations=2,
        directed=False,
        random_state=seed,
    )
    return a.obs["replay"].astype(int).to_numpy()


def best(ref, y):
    counts = np.bincount(y)
    overlap = np.bincount(y[ref], minlength=len(counts))
    score = overlap / (ref.sum() + counts - overlap)
    idx = score.argmax()
    return dict(
        label=idx,
        size=counts[idx],
        shared=overlap[idx],
        jaccard=score[idx],
        recall=overlap[idx] / ref.sum(),
        precision=overlap[idx] / counts[idx],
    )


def run():
    OUT.mkdir(exist_ok=True, parents=True)
    a = reads()
    old = a.obs.microglia_leiden_r05.astype(int).to_numpy()
    ref = old == 7
    original = a.obsp["connectivities"].copy()
    rawpcs = a.obsm["X_pca"].copy()
    ids = a.obs.cell_uid.to_numpy()
    trace = pd.DataFrame({"uid": ids, "original": old})
    rows = []

    def record(name, seed=0, graph=True):
        if graph:
            sc.pp.neighbors(a, n_neighbors=15, use_rep="X_pca_harmony", random_state=0)
        y = leiden(a, seed=seed)
        trace[name] = y
        overlap = original.minimum(a.obsp["connectivities"]).sum() / original.sum()
        row = dict(
            stage=name,
            ari=adjusted_rand_score(old, y),
            graph_overlap=overlap,
            clusters=len(set(y)),
            **best(ref, y),
        )
        rows.append(row)
        print(row, flush=True)
        pd.DataFrame(rows).to_csv(OUT / "replay.csv", index=False)
        trace.to_csv(OUT / "replay_cells.csv.gz", index=False)

    record("saved_graph", graph=False)
    for seed in range(1, 20):
        record(f"saved_graph_seed{seed}", seed, False)
    record("saved_harmony")
    harmony(a, "dataset_id")
    record("saved_pca")
    a.X = a.layers["logexpr"].copy()
    hvg = a.var.highly_variable.to_numpy().copy()
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat")
    print("HVG intersection", sum(hvg & a.var.highly_variable.to_numpy()), flush=True)
    sc.pp.pca(a, n_comps=50, mask_var="highly_variable", random_state=0)
    print("Max absolute PCA diff", abs(a.obsm["X_pca"] - rawpcs).max(), flush=True)
    harmony(a, "dataset_id")
    record("saved_logexpr")
    a.obsm["X_pca_harmony"] = rawpcs
    record("uncorrected_pca")
    b = a[:, hvg].copy()
    sc.pp.scale(b, max_value=10)
    sc.pp.pca(b, n_comps=50, random_state=0, svd_solver="arpack")
    harmony(b, "dataset_id")
    a.obsm["X_pca_harmony"] = b.obsm["X_pca_harmony"]
    record("scaled_logexpr")
    if MANUAL.exists():
        manual = ad.read_h5ad(MANUAL, backed="r")
        m = manual.obs.set_index("cell_uid", verify_integrity=True)[
            "microglia_leiden_r1_5"
        ].astype(str)
        assert m.index.isin(ids).any()
        keep = ["3", *[str(i) for i in range(7, 18)], "20"]
        trace["manual"] = m.reindex(ids).fillna("missing").to_numpy()
        trace["selected08b"] = trace.manual.isin(keep)
        trace[["uid", "original", "manual", "selected08b"]].to_csv(
            OUT / "manual08_selection.csv.gz", index=False
        )
        print("manual overlap", trace.loc[ref, "selected08b"].sum())
    else:
        print("08 manual snapshot unavailable", flush=True)


if __name__ == "__main__":
    with threadpool_limits(1):
        run()
