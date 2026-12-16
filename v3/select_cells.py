"""Select complete first-stage clusters with no disease labels or previous assignments."""

import sys

import numpy as np
import pandas as pd
from audit_inputs import require
from graph import igraph_from_weights, leiden, neighbors, save_graph, weights
from settings import FIRST, LINEAGES, PLOT_PANELS, RUN, save
from sklearn.metrics import adjusted_rand_score

Z = ["Z_" + name for name in FIRST]


def selection(obs, lab, prefix="Z_"):
    scores = obs[[prefix + name for name in FIRST]].groupby(lab).mean()
    scores.columns = FIRST
    selected = (scores.ge(1).sum(axis=1) >= 2) | scores.ge(2).any(axis=1)
    scores["selected"] = selected
    scores["core"] = selected & scores[["Microglia", "Identity"]].ge(1).any(axis=1)
    scores["reason"] = [
        "; ".join(f"{k}={row[k]:.2f}" for k in FIRST if row[k] >= 1) or "all <1"
        for _, row in scores.iterrows()
    ]
    return scores


def audit_first(obs, idx, name, scores, labels):
    """Post hoc marker annotations do not change the selection."""
    counts = pd.read_pickle(RUN / "panel.pkl")
    log = np.log1p(counts.div(obs.total_counts, axis=0) * 10000)
    avg = log.groupby(labels).mean()
    hits = counts.gt(0).astype(float).mask(counts.isna())
    save(avg, "first_marker_mean")
    save(hits.groupby(labels).mean(), "first_marker_fraction")
    lineage = pd.DataFrame(
        {
            k: avg[PLOT_PANELS[k]].mean(axis=1)
            for k in [*LINEAGES, "Microglia", "Identity", "Macrophage"]
        }
    )
    save(lineage, "first_lineages")
    scores["top_panel"] = lineage.idxmax(axis=1)
    o = obs.copy()
    o["cluster"] = labels
    o["selected"] = o.cluster.map(scores.selected)
    o["core"] = o.cluster.map(scores.core)
    o["annotation"] = o.cluster.map(scores.top_panel)
    o.to_pickle(RUN / "first.pkl")
    scores["n"] = o.groupby("cluster").size()
    scores["SMA"] = o.group.eq("SMA").groupby(labels).sum()
    scores["Con"] = o.group.eq("Con").groupby(labels).sum()
    scores["n_studies"] = o.groupby("cluster").gse.nunique()
    scores["n_samples"] = o.groupby("cluster").sample_id.nunique()
    for col in ["total_counts", "n_genes_by_counts", "pct_counts_mt"]:
        scores[col] = o.groupby("cluster")[col].median()
    save(scores.rename_axis("cluster"), "selection")
    for col in ("gse", "sample_id", "group"):
        save(pd.crosstab(o.cluster, o[col]), "first_" + col)
    print(
        name,
        len(scores),
        "selected",
        scores.selected.sum(),
        o.selected.sum(),
        "core",
        o.core.sum(),
    )


def mixing(obs, index):
    labels = obs.gse.to_numpy()
    return (
        pd.Series((labels[index[:, 1:15]] == labels[:, None]).mean(axis=1), index=obs.index)
        .groupby(obs.gse)
        .mean()
    )


def run(method, repeat):
    obs = pd.read_pickle(RUN / "cells.pkl")
    tag = "first_" + method
    linear = np.load(RUN / "first_linear.npz")
    require(np.array_equal(linear["ids"], obs.index), "row order")
    z = linear[method]
    if repeat:
        knn = np.load(RUN / f"{tag}_knn.npz")
        idx, dist = knn["index"], knn["dist"]
    else:
        idx, dist = neighbors(z, 15)
    w = weights(idx, dist, 15)
    if not repeat:
        save_graph(tag, z, idx, dist, w)
        save(mixing(obs, idx).rename("same_gse"), "mixing_" + tag)
    graph = igraph_from_weights(w)
    runs = ([(3, i) for i in range(1, 5)] + [(2, 0), (4, 0)]) if repeat else [(3, 0)]
    tables = []
    for res, seed in runs:
        lab = leiden(graph, res, seed)
        scores = selection(obs, lab)
        keep = scores.selected.to_numpy()[lab]
        if method == "harmony" and not repeat:
            audit_first(obs, idx, tag, scores, lab)
            global_scores = selection(obs, lab, "global_")
            save(global_scores.rename_axis("cluster"), "selection_global")
            print("global", global_scores.selected.to_numpy()[lab].sum())
        base = pd.read_pickle(RUN / "first.pkl")
        same = (base.selected & keep).sum()
        tables.append(
            {
                "method": method,
                "res": res,
                "seed": seed,
                "n_clusters": len(scores),
                "n_selected": scores.selected.sum(),
                "cells": keep.sum(),
                "overlap": same,
                "jaccard": same / (base.selected | keep).sum(),
                "ari": adjusted_rand_score(base.cluster, lab),
            }
        )
        print(tables[-1])
    save(pd.DataFrame(tables), "check_" + tag + ("_repeat" if repeat else ""), False)


if __name__ == "__main__":
    run(sys.argv[1], "repeat" in sys.argv)
