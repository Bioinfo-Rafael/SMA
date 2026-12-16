"""Evaluate unsupervised partition stability before inspecting SMA proportions."""

import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score as ari

H = Path(__file__).resolve().parent
T = H / "tables/seven"
meta = pd.read_csv(H / "tables/first6/selected.csv", index_col="uid")
state = pd.read_csv(H / "frozen6/first6/state.csv.gz", index_col=0)
design = {
    "all": [],
    "no18": [18],
    "no41": [41],
    "neither": [18, 41],
    "min1pct": [18, 41],
}
common = meta.index[~meta.source.isin([18, 41])]
ref = "s0_k15_r1.0"


def rate(m, mask):
    sm = m.group.eq("SMA").values
    sn = int((sm & mask).sum())
    cn = int((~sm & mask).sum())
    return {
        "n": sn + cn,
        "sma": sn,
        "con": cn,
        "fold": sn / sm.sum() / (cn / (~sm).sum()) if cn else np.inf,
    }


def match(mask, labels, m):
    total = np.bincount(labels)
    overlap = np.bincount(labels[mask], minlength=len(total))
    j = overlap / (mask.sum() + total - overlap)
    i = int(j.argmax())
    return dict(best=i, shared=int(overlap[i]), j=j[i], **rate(m, labels == i))


def save(rows, name):
    pd.DataFrame(rows).to_csv(T / f"{name}.csv", index=False, float_format="%.7g")


def review(method):
    trials = []
    grid = []
    clusters = []
    sets = []
    transitions = []
    paired = []
    summary = []
    prefix = "s" if method == "pca" else "t"
    suffix = "k15_r1.0"
    store = {}
    for tag, exclude in design.items():
        df = pd.read_csv(T / f"{tag}_{method}_labels.csv.gz", index_col="uid")
        assert df.index.equals(meta.index[~meta.source.isin(exclude)])
        m = meta.loc[df.index]
        y = df[ref].values
        assert np.array_equal(y, pd.read_csv(T / f"{tag}_{method}_map.csv.gz").cluster)
        common_rows = df.loc[common]
        store[tag] = common_rows
        anchor = m.scvi_0_15_1.eq(2).values
        assert anchor.sum() == 238
        for k in [10, 15, 20]:
            for r in [0.7, 1.0, 1.3]:
                names = [f"{prefix}{seed}_k{k}_r{r}" for seed in range(5)]
                a = [ari(df[i], df[j]) for i, j in combinations(names, 2)]
                hits = [match(anchor, df[col].values, m) for col in names]
                grid.append(
                    {
                        "tag": tag,
                        "k": k,
                        "res": r,
                        "ari_median": np.median(a),
                        "ari_min": min(a),
                        "n_clusters": np.median(df[names].nunique()),
                        "J_median": np.median([i["j"] for i in hits]),
                        "J_min": min(i["j"] for i in hits),
                        "fold_min": min(i["fold"] for i in hits),
                        "fold_median": np.median([i["fold"] for i in hits]),
                    }
                )
        for c in [2, 3, 9, 12, 13, 15, 16, 17]:
            mask = m.scvi_0_15_1.eq(c).values
            if not mask.any():
                continue
            for run in df.columns:
                result = match(mask, df[run].values, m)
                trials.append(
                    dict(tag=tag, source=c, available=mask.sum(), run=run, **result)
                )
            base = match(mask, y, m)
            other = [
                match(mask, df[f"{prefix}{seed}_{suffix}"].values, m)
                for seed in range(5)
            ]
            summary.append(
                dict(
                    tag=tag,
                    source=c,
                    available=mask.sum(),
                    **base,
                    j_min=min(h["j"] for h in other),
                    j_med=np.median([h["j"] for h in other]),
                    fold_min=min(h["fold"] for h in other),
                    fold_max=max(h["fold"] for h in other),
                )
            )
        for c in sorted(np.unique(y)):
            mask = y == c
            v = state.loc[m.index[mask]]
            row = dict(
                tag=tag,
                cluster=c,
                **rate(m, mask),
                old=m.old.values[mask].sum(),
                prior211=m.target.values[mask].sum(),
                prior2=anchor[mask].sum(),
                cycle=m.cycle[mask].sum(),
                **v[
                    ["homeostatic", "DAM", "complement", "Dusp1", "Lgals1", "Trem2"]
                ].mean(),
            )
            for phase, cols in [
                ("leiden", [f"s{j}_{suffix}" for j in range(1, 5)]),
                ("seed", [f"{prefix}{j}_{suffix}" for j in range(1, 5)]),
                ("grid", [i for i in df if i.startswith("s0_") and i != ref]),
            ]:
                hits = [match(mask, df[i].values, m) for i in cols]
                j = [g["j"] for g in hits]
                row.update(
                    {
                        phase + "_median": np.median(j),
                        phase + "_min": min(j),
                        phase + "_fail": sum(q < 0.60 for q in j),
                        phase + "_up": np.mean([g["fold"] > 1 for g in hits]),
                    }
                )
            row["screen"] = (
                row["n"] >= 30
                and row["fold"] >= 1.5
                and min(row["seed_median"], row["grid_median"]) >= 0.6
                and min(row["seed_up"], row["grid_up"]) >= 0.8
            )
            clusters.append(row)
        for old in sorted(m.scvi_0_15_1.unique()):
            for new, n in pd.Series(y[m.scvi_0_15_1 == old]).value_counts().items():
                transitions.append(
                    {"tag": tag, "previous": old, "current": new, "n": n}
                )
        sets.append(
            {
                "tag": tag,
                "n": len(m),
                "sma": m.group.eq("SMA").sum(),
                "con": m.group.eq("Con").sum(),
                "old": m.old.sum(),
                "prior211": m.target.sum(),
                "suspect": m.scvi_0_15_1.isin([13, 16, 17]).sum(),
                "clusters": len(np.unique(y)),
                "only_sma": sum(
                    row["con"] == 0 for row in clusters if row["tag"] == tag
                ),
                "ari6": ari(m[method + "_0_15_1"], y),
            }
        )
    for tag, df in store.items():
        within = [
            ari(df[f"{prefix}{i}_{suffix}"], df[f"{prefix}{j}_{suffix}"])
            for i, j in combinations(range(5), 2)
        ]
        between = [
            ari(df[f"{prefix}{i}_{suffix}"], store["all"][f"{prefix}{i}_{suffix}"])
            for i in range(5)
        ]
        paired.append(
            {
                "tag": tag,
                "within_median": np.median(within),
                "within_min": min(within),
                "within_max": max(within),
                "same_seed_median": np.median(between),
                "same_seed_min": min(between),
                "same_seed_max": max(between),
            }
        )
    for obj, key in [
        (sets, "inputs"),
        (trials, "trials"),
        (grid, "grid"),
        (clusters, "clusters"),
        (summary, "targets"),
        (transitions, "transition"),
        (paired, "paired"),
    ]:
        save(obj, method + "_" + key)
    print(pd.DataFrame(sets).round(3))
    print(pd.DataFrame(paired).round(3).to_string(index=False))
    print(pd.DataFrame(summary).query("source==2").round(3).to_string(index=False))
    print(
        pd.DataFrame(grid)
        .sort_values("ari_median", ascending=False)
        .groupby("tag")
        .head(1)
        .round(3)
        .to_string(index=False)
    )
    print(
        pd.DataFrame(clusters)
        .query("screen")[
            [
                "tag",
                "cluster",
                "n",
                "sma",
                "con",
                "fold",
                "prior2",
                "seed_median",
                "grid_median",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    for method in sys.argv[1:] or ["pca", "scvi"]:
        review(method)


def persistence(method):
    prefix = "t" if method == "scvi" else "s"
    rows = []
    exclusive = []
    for tag in design:
        df = pd.read_csv(T / f"{tag}_{method}_labels.csv.gz", index_col="uid")
        m = meta.loc[df.index]
        runs = {k: df[k].values for k in df if k.startswith(prefix)}
        for c in sorted(m.scvi_0_15_1.unique()):
            mask = m.scvi_0_15_1.eq(c).values
            hits = [match(mask, y, m) for y in runs.values()]
            rows.append(
                {
                    "tag": tag,
                    "source": c,
                    "available": mask.sum(),
                    "j_min": min(h["j"] for h in hits),
                    "j_med": np.median([h["j"] for h in hits]),
                    "passing": sum(h["j"] >= 0.60 for h in hits),
                    "fold_min": min(h["fold"] for h in hits),
                    "fold_max": max(h["fold"] for h in hits),
                }
            )
        for col, y in runs.items():
            for z in sorted(set(y) - set(y[m.group.eq("Con").values])):
                mask = y == z
                source = m.scvi_0_15_1[mask].value_counts()
                other = [
                    match(mask, a, m)
                    for k, a in runs.items()
                    if k[2:] == col[2:] and k != col
                ]
                other_grid = [match(mask, a, m) for k, a in runs.items() if k != col]
                exclusive.append(
                    {
                        "method": method,
                        "tag": tag,
                        "run": col,
                        "cluster": z,
                        "size": mask.sum(),
                        "prior": source.index[0],
                        "n_prior": source.iloc[0],
                        "cycle": m.cycle[mask].sum(),
                        "j_min": min(i["j"] for i in other),
                        "j_median": np.median([i["j"] for i in other]),
                        "seed_hits": sum(i["j"] >= 0.60 for i in other),
                        "seed_exclusive": sum(
                            i["j"] >= 0.60 and i["con"] == 0 for i in other
                        ),
                        "grid_exclusive": sum(
                            i["j"] >= 0.60 and i["con"] == 0 for i in other_grid
                        ),
                    }
                )
    save(rows, method + "_persistence")
    return exclusive


if __name__ == "__main__" and not sys.argv[1:]:
    save(persistence("scvi") + persistence("pca"), "exclusive")
