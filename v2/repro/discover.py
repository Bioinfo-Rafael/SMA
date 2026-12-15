"""Blind within-study discovery and robustness to analysis choices, with cell-level output."""

from itertools import product
import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from prepare import OUT, CFG, GENES
from replay import leiden

R = CFG["reference"]
G = CFG["grid"]


def embed(a, pc, scale, seed, depth=False, hvg=None, holdout=True):
    b = ad.AnnData(
        a.X.copy(),
        var=pd.DataFrame(index=a.var_names),
        obs=pd.DataFrame(index=a.obs_names),
    )
    if depth:
        assert (b.X.sum(axis=1).A1 >= CFG["depth"]).all()
        sc.pp.downsample_counts(b, counts_per_cell=CFG["depth"], random_state=seed)
        assert (b.X.sum(axis=1).A1 == CFG["depth"]).all()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    removed = set(GENES if holdout else []) | set(
        ["Smn1", "Xist", "Ddx3y", "Eif2s3y", "Kdm5d", "Uty"]
    )
    keep = (
        (~b.var_names.str.startswith(("mt-", "Rps", "Rpl", "Hba-", "Hbb-")))
        & ~b.var_names.isin(removed)
        & (b.X.getnnz(axis=0) >= 5)
    )
    b = b[:, keep].copy()
    sc.pp.highly_variable_genes(b, n_top_genes=hvg or R["hvg"], flavor="seurat")
    b = b[:, b.var.highly_variable].copy()
    if scale:
        sc.pp.scale(b, max_value=10)
    sc.pp.pca(b, n_comps=pc, svd_solver="arpack", random_state=seed)
    return b


def graph(b, pc, k, seed):
    sc.pp.neighbors(
        b,
        random_state=seed,
        n_neighbors=k,
        n_pcs=pc,
        use_rep="X_pca",
        transformer="sklearn",
    )


def fit(a, seed=0, depth=False, hvg=None, holdout=True):
    b = embed(a, R["pc"], R["scale"], seed, depth, hvg, holdout)
    graph(b, R["pc"], R["k"], seed)
    return leiden(b, R["res"], seed), b


def run(a, study):
    b = a[(a.obs.study == study) & a.obs.core].copy()
    runs = {}
    settings = []
    features = []

    def save(tag, sub, y, seed=0, pc=R["pc"], k=R["k"], res=R["res"], scale=R["scale"]):
        run = f"{tag}_{len(settings):03}"
        runs[run] = pd.Series(y, index=sub.obs_names)
        settings.append(
            dict(
                run=run,
                family=tag,
                seed=seed,
                pc=pc,
                k=k,
                res=res,
                scale=scale,
                n=len(y),
            )
        )
        features.append(pd.DataFrame(dict(run=run, gene=sub.var_names)))

    y, ref = fit(b)
    save("reference", ref, y)
    print(study, len(b.obs), np.bincount(y), flush=True)
    for scale, pc in product(G["scale"], G["pc"]):
        sub = embed(b, pc, scale, 0)
        for k in G["k"]:
            graph(sub, pc, k, 0)
            for res in G["res"]:
                save("grid", sub, leiden(sub, res), 0, pc, k, res, scale)
    for seed in CFG["seeds"]:
        save("seed", ref, leiden(ref, R["res"], seed), seed)
        rng = np.random.default_rng(seed)
        idx = np.sort(
            rng.choice(len(b), size=int(len(b) * CFG["subsample"]), replace=False)
        )
        y1, s = fit(b[idx], seed)
        save("subsample", s, y1, seed)
        y2, s = fit(b, seed, depth=True)
        save("depth", s, y2, seed)
        # Library-balanced sensitivity only. Do not use the disease label.
        sets = [
            np.flatnonzero(b.obs.gsm.to_numpy() == g)
            for g in sorted(b.obs.gsm.unique())
        ]
        idx = np.sort(
            np.concatenate(
                [rng.choice(i, min(map(len, sets)), replace=False) for i in sets]
            )
        )
        y3, s = fit(b[idx], seed)
        save("balanced", s, y3, seed)
    for name, sub, opts in [
        ("inclusive", a[(a.obs.study == study) & a.obs.singlet], {}),
        (
            "strict",
            b[
                (b.obs.pct_counts_mt <= 10)
                & (b.obs.n_genes_by_counts >= 500)
                & (b.obs.resident_hits >= 3)
            ],
            {},
        ),
        (
            "scrublet_tail",
            b[
                b.obs.doublet_score
                < b.obs.groupby("gsm", observed=True).doublet_score.transform(
                    lambda x: x.quantile(0.95)
                )
            ],
            {},
        ),
        ("hvg3000", b, {"hvg": 3000}),
        ("hvg1000", b, {"hvg": 1000}),
        ("include_markers", b, {"holdout": False}),
    ]:
        y4, s = fit(sub, **opts)
        save(name, s, y4)
    out = OUT / study
    out.mkdir(exist_ok=True)
    idx = a.obs_names[a.obs.study == study]
    lab = pd.DataFrame(runs, index=idx).fillna(-1).astype(int)
    lab.to_csv(out / "memberships.csv.gz", index_label="uid")
    pd.DataFrame(settings).to_csv(out / "settings.csv", index=False)
    pd.concat(features).to_csv(out / "features.csv.gz", index=False)
    ref.obs["cluster"] = y
    ref.write_h5ad(out / "reference.h5ad")
    for item in settings:
        if item["family"] == "seed" and item["seed"] == 0:
            assert (lab.iloc[:, 0] == lab[item["run"]]).all()
    print(study, "complete", lab.shape, flush=True)


if __name__ == "__main__":
    with threadpool_limits(1):
        a = ad.read_h5ad(OUT / "counts.h5ad")
        for study in sorted(a.obs.study.unique()):
            run(a, study)
