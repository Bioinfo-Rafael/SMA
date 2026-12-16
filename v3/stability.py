"""Use one exact k=20 search per embedding and reuse its prefixes in 45 partitions."""

import sys

import numpy as np
import pandas as pd
from audit_inputs import require
from graph import igraph_from_weights, leiden, neighbors, save_graph, weights
from settings import GRID, RUN, save
from sklearn.metrics import adjusted_rand_score


def proportions(groups, lab):
    n = np.bincount(lab)
    sma, con = [np.bincount(lab[groups == g], minlength=len(n)) for g in ["SMA", "Con"]]
    sf, cf = sma / max(sma.sum(), 1), con / max(con.sum(), 1)
    rate = np.divide(sf, cf, out=np.full(len(n), np.nan), where=cf > 0)
    return pd.DataFrame(
        {
            "n": n,
            "SMA": sma,
            "Con": con,
            "SMA_fraction": sf,
            "Con_fraction": cf,
            "ratio": rate,
            "difference": sf - cf,
        }
    ).rename_axis("cluster")


def match(reference, trial):
    cross = pd.crosstab(reference, trial).to_numpy()
    a, b = cross.sum(axis=1), cross.sum(axis=0)
    j = cross / (a[:, None] + b - cross)
    dest = j.argmax(axis=1)
    common = cross[np.arange(len(a)), dest]
    return pd.DataFrame(
        {
            "cluster": np.unique(reference),
            "match": np.unique(trial)[dest],
            "overlap": common,
            "jaccard": j.max(axis=1),
            "recall": common / a,
            "purity": common / b[dest],
            "ari": adjusted_rand_score(reference, trial),
        }
    )


def summarize(detail):
    rows = []
    for cl, block in detail.groupby("cluster"):
        same_settings = block.loc[block.k.eq(15) & block.res.eq(1.0)]
        same_seed = block.loc[block.seed.eq(0)]
        row = {
            "cluster": cl,
            "J60": int((block.jaccard >= 0.6).sum()),
            "Jmed": block.jaccard.median(),
            "Jmin": block.jaccard.min(),
            "recall": block.recall.median(),
            "purity": block.purity.median(),
            "above1": int((block.ratio > 1).sum()),
            "defined": block.ratio.count(),
        }
        for name, test in [("seed", same_settings), ("params", same_seed)]:
            row["J_" + name] = test.jaccard.median()
            row["up_" + name] = (test.ratio > 1).mean()
        rows.append(row)
    return pd.DataFrame(rows).set_index("cluster")


def run(scope, method):
    tag = f"{scope}_{method}"
    inp = np.load(RUN / f"{scope}_linear.npz")
    obs = pd.read_pickle(RUN / "first.pkl").loc[inp["ids"]]
    coords = np.load(RUN / f"{tag}_0_30.npy") if method == "scvi" else inp[method]
    require(coords.shape == (len(obs), 30), tag)
    idx, dist = neighbors(coords)
    groups = obs.group.to_numpy()
    gse = obs.gse.to_numpy()
    same = (gse[idx[:, 1:15]] == gse[:, None]).mean(axis=1)
    mixed = pd.Series(same, index=obs.index).groupby(obs.gse).mean()
    save(mixed.rename("same_gse"), "mixing_" + tag)
    labels = {}
    detail = []
    for k in [15, 10, 20]:
        w = weights(idx, dist, k)
        graph = igraph_from_weights(w)
        if k == 15:
            save_graph(tag, coords, idx, dist, w)
            base = leiden(graph, 1.0, 0)
            base_stats = proportions(groups, base)
            pd.Series(base, index=obs.index, name="cluster").to_pickle(RUN / f"{tag}.pkl")
            save(base_stats, "composition_" + tag)
            print(tag, "base", len(base_stats))
        for kk, res, seed in GRID:
            if k != kk:
                continue
            key = f"k{k}_r{res}_s{seed}"
            if (k, res, seed) == (15, 1.0, 0):
                labels[key] = base
                continue
            trial = leiden(graph, res, seed)
            labels[key] = trial
            block = match(base, trial)
            block["ratio"] = block.match.map(proportions(groups, trial).ratio)
            detail.append(block.assign(k=k, res=res, seed=seed, run=key))
        print(tag, k, len(labels))
        del graph
    df = pd.concat(detail, ignore_index=True)
    dfout = base_stats.join(summarize(df))
    dfout["priority"] = (
        dfout.n.ge(30)
        & dfout.ratio.ge(1.5)
        & dfout.J_seed.ge(0.6)
        & dfout.J_params.ge(0.6)
        & dfout.up_seed.ge(0.8)
        & dfout.up_params.ge(0.8)
    )
    save(df, "trials_" + tag, False)
    save(dfout, "stability_" + tag)
    pd.DataFrame(labels, index=obs.index, dtype="int16").to_pickle(RUN / f"{tag}_grid.pkl")


if __name__ == "__main__":
    run(*sys.argv[1:3])
