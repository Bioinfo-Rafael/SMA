"""One change at a time in the nine-study count cohort. No fitting on old labels."""

import sys

import numpy as np
import pandas as pd
import scanpy as sc
from embed import harmony
from features import log_expression, select_hvg, shared_counts
from graph import igraph_from_weights, leiden, neighbors, weights
from settings import RUN, SCOPES, SPINAL, save
from stability import match, proportions


def evaluate(z, ids, tag, method, reference, groups):
    knn, dist = neighbors(z, 15)
    graph = igraph_from_weights(weights(knn, dist, 15))
    labels = leiden(graph, 1.0, 0)
    sub = reference.loc[ids].to_numpy()
    comp = proportions(groups.loc[ids].to_numpy(), labels)
    result = match(sub, labels)
    for name in ["ratio", "SMA", "Con", "n"]:
        result[name] = result.match.map(comp[name])
    result["kept"] = result.cluster.map(pd.Series(sub).value_counts())
    result["starting"] = result.cluster.map(reference.value_counts())
    result["cells"] = len(ids)
    result["analysis"] = tag
    result["method"] = method
    return result


def run(kind):
    base = pd.read_pickle(RUN / "first.pkl")
    studies = SCOPES["count9"]
    selected = base[base.selected & base.gse.isin(studies)]
    groups = selected.group
    ids = selected.index
    rows = []
    if kind == "model":
        for scope in ["count9", "count10"]:
            reference = pd.read_pickle(RUN / f"{scope}_scvi.pkl")
            for seed, dim in [(s, 30) for s in range(1, 5)] + [(0, 20), (0, 50)]:
                z = np.load(RUN / f"{scope}_scvi_{seed}_{dim}.npy")
                rows.append(
                    evaluate(
                        z,
                        reference.index,
                        f"seed{seed}_dim{dim}",
                        scope + "_scvi",
                        reference,
                        base.group,
                    )
                )
    else:
        a = shared_counts(selected, studies)
        ref = pd.read_pickle(RUN / "count9_harmony.pkl")
        trials = {
            "inputs": ["core", "spinal", "author", "hvg1000", "hvg3000", "soupx"],
            "balance": [f"balance{s}" for s in range(5)],
            "omitA": studies[:5],
            "omitB": studies[5:],
        }
        if kind == "inputs":
            for dim in [20, 50]:
                pc = np.load(RUN / "count9_pc50.npy")[:, :dim]
                rows.append(
                    evaluate(
                        harmony(pc, selected), ids, f"dim{dim}", "count9_harmony", ref, groups
                    )
                )
        for name in trials[kind]:
            mask = np.ones(len(ids), dtype=bool)
            if name == "core":
                mask = selected.core.to_numpy()
            elif name == "spinal":
                mask = selected.gse.isin(SPINAL).to_numpy()
            elif name == "author":
                mask = (~selected.gse.eq("GSE242939") | selected.author_cut.eq(True)).to_numpy()
            elif name.startswith("balance"):
                n = selected.gse.value_counts().min()
                subset = selected.groupby("gse").sample(n=int(n), random_state=int(name[-1]))
                mask = ids.isin(subset.index)
            elif name.startswith("GSE"):
                mask = selected.gse.ne(name).to_numpy()
            substudies = selected.gse[mask].unique()
            if name == "soupx":
                import anndata as ad

                corrected = ad.read_h5ad(RUN / "corrected.h5ad")
                x = a.copy()
                # Replace only the log expression for the same 21,502 cortex cells before HVG.
                keep = x.obs.gse.eq("GSE206330").to_numpy()
                x.X = log_expression(x.X, x.obs.total_counts)
                from scipy import sparse

                cortex = corrected[x.obs_names[keep], x.var_names].X
                lo, hi = np.flatnonzero(keep)[[0, -1]]
                x.X = sparse.vstack([x.X[:lo], cortex, x.X[hi + 1 :]], format="csr")
            elif len(substudies) < len(studies):
                x = shared_counts(selected.loc[mask], list(substudies))
            else:
                x = a[mask].copy()
            tag = "sens_" + name
            number = int(name[3:]) if name.startswith("hvg") else 2000
            y = select_hvg(x, tag, number, logged=name == "soupx")
            sc.pp.pca(y, n_comps=50, random_state=0, svd_solver="arpack")
            pc = y.obsm["X_pca"][:, :30]
            z = harmony(pc, y.obs)
            rows.append(evaluate(z, y.obs_names, name, "count9_harmony", ref, groups))
            print(name, len(y))
            del x, y
    save(pd.concat(rows), "sensitivity_" + kind, False)


if __name__ == "__main__":
    run(sys.argv[1])
