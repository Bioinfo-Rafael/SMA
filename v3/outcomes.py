"""Summarize candidate-cluster composition, biological controls, and overlap of marker lists."""

from itertools import combinations

import numpy as np
import pandas as pd
from audit_inputs import require
from settings import HERE, RUN, SCOPES, SMA, TABLE, TPM, save
from states import TAGS, flags


def read(name, index=None):
    return pd.read_csv(TABLE / f"{name}.csv", index_col=index)


def cluster_summary():
    entries = []
    priority = {}
    top = {}
    rank_check = []
    for tag in TAGS:
        stat = read("stability_" + tag, 0)
        trials = read("trials_" + tag)
        markers = read("top100_" + tag)
        reranked = pd.read_csv(RUN / f"recheck_{tag}.csv")
        top[tag] = {i: g.gene.tolist() for i, g in markers.groupby("cluster")}
        for cl, genes in top[tag].items():
            verify = reranked[str(cl)].to_numpy()
            rank_check.append(
                dict(
                    tag=tag,
                    cluster=cl,
                    **{
                        f"shared_{n}": len(set(genes[:n]) & set(verify[:n])) for n in [15, 50, 100]
                    },
                )
            )
        entries.append(
            {
                "analysis": tag,
                "cells": stat.n.sum(),
                "clusters": len(stat),
                "median_ARI": trials.groupby("run").ari.first().median(),
                "stable": (stat.J60 >= 36).sum(),
                "priority": stat.priority.sum(),
            }
        )
        for cl in stat.index[stat.priority]:
            key = f"{tag}_{cl}"
            lab = pd.read_pickle(RUN / f"{tag}.pkl")
            priority[key] = lab.index[lab.eq(cl)]
    save(pd.DataFrame(entries), "analysis", False)
    save(pd.DataFrame(rank_check), "rank_validation", False)
    rows = []
    for one, two in combinations(priority, 2):
        x, y = priority[one], priority[two]
        a, i = one.rsplit("_", 1)
        b, j = two.rsplit("_", 1)
        cross = x.intersection(y)
        rows.append(
            dict(
                a=one,
                b=two,
                shared=len(cross),
                SMA_study=cross.str.startswith(SMA).sum(),
                J=len(cross) / len(x.union(y)),
                **{
                    f"genes_{k}": len(set(top[a][int(i)][:k]) & set(top[b][int(j)][:k]))
                    for k in [15, 50, 100]
                },
            )
        )
    save(pd.DataFrame(rows), "priority_pairs", False)
    methods = []
    for r in read("matches").itertuples():
        g = top[r.reference][r.cluster]
        h = top[r.compared][r.match]
        methods.append(
            dict(
                reference=r.reference,
                cluster=r.cluster,
                compared=r.compared,
                match=r.match,
                **{f"shared_{k}": len(set(g[:k]) & set(h[:k])) for k in [15, 50, 100]},
            )
        )
    save(pd.DataFrame(methods), "matched_genes", False)
    return priority


def compare_states(priority):
    first = pd.read_pickle(RUN / "first.pkl")
    o = first.loc[first.selected & first.gse.ne(TPM)]
    x = pd.read_pickle(RUN / "panel.pkl").loc[o.index]
    log = np.log1p(x.div(o.total_counts, axis=0) * 10000)
    f = flags(x)
    base = f.resident & ~f.cycling
    panels = {
        "triple": f.triple,
        "home_triple": f.triple_home,
        "home_no_late": f.triple_lowDAM,
        "high": f.high,
        "cycling": f.cycling,
    }
    groups = {}
    for tag, idx in priority.items():
        groups[tag] = o.index.isin(idx)
    for feature, m in panels.items():
        groups[feature] = base & m if feature != "cycling" else m & f.resident
    # Reported pooled comparisons never combine studies, ages or interventions.
    units = ["gse", "age", "genotype", "treatment"]
    results = []
    for key, mask in groups.items():
        den = base if key in panels and key != "cycling" else o.selected
        table = o[units].assign(positive=mask, den=den)
        if key in priority:
            scope = key.split("_")[0]
            table = table[table.gse.isin(SCOPES[scope])]
        by = table.groupby(units, observed=True)[["positive", "den"]].sum()
        results.append(
            by.assign(state=key, fraction=by.positive / by.den.replace(0, np.nan)).reset_index()
        )
    save(pd.concat(results), "by_condition", False)
    states = {
        "triple": base & f.triple,
        "without_triple": base & ~f.triple,
        "triple_home": base & f.triple_home,
        "triple_home_lowDAM": base & f.triple_lowDAM,
        "cycling": f.resident & f.cycling,
        "late": base & f.late,
        "no_late": base & ~f.late,
    }
    rows = []
    for scope, mask in states.items():
        for study in [SMA, "GSE295514", "GSE287569"]:
            hit = mask & o.gse.eq(study)
            if not hit.any():
                continue
            available = x[hit].notna().sum()
            rows.append(
                pd.DataFrame(
                    {
                        "study": study,
                        "state": scope,
                        "n": hit.sum(),
                        "den": available,
                        "detected": x[hit].gt(0).sum(),
                        "mean_log": log[hit].mean(),
                        "fraction": x[hit].gt(0).sum() / available.replace(0, np.nan),
                    }
                )
            )
    save(pd.concat(rows).rename_axis("gene").reset_index(), "state_markers", False)
    pop = o.loc[base & o.gse.eq(SMA)]
    # Known stress and sex-associated signals; Xist is detection, not individual sex.
    flag = f.loc[pop.index]
    t = flag.groupby([pop.group, flag.xist.rename("Xist_detected")])
    summary = t[["triple", "high", "triple_home", "stress"]].sum().assign(n=t.size())
    save(summary, "xist")
    ref = pd.read_csv(HERE / "reference.csv.gz")
    for name in ["local06_7", "report9_pca5_scvi7"]:
        ids = pd.Index(ref.loc[ref.reference.eq(name), "cell_uid"])
        require(ids.is_unique, name)
    n = first.loc[first.selected].groupby("gse").size()
    old = read("qc", 0)
    old["selected"] = n
    old["fraction"] = n / old.final
    save(old[["final", "selected", "fraction"]], "first_yield")


if __name__ == "__main__":
    compare_states(cluster_summary())
