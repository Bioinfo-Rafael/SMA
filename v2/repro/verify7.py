"""Audit report tables without refitting. Run from a checkout with the report 6 inputs."""

from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
T = H / "tables/seven"
S = H / "tables/first6"
m = pd.read_csv(S / "selected.csv", index_col="uid")
assert len(m) == 4477 and m.index.is_unique
summary = []
peaks = []
for method in ("pca", "scvi"):
    grids = pd.read_csv(T / f"{method}_grid.csv")
    assert len(grids) == 45
    grids = grids[grids.tag != "min1pct"]
    scores = (
        grids.groupby(["k", "res"])
        .agg(
            median_ari=("ari_median", "median"),
            worst_J=("J_min", "min"),
            min_ari=("ari_min", "min"),
            median_clusters=("n_clusters", "median"),
        )
        .reset_index()
    )
    scores.to_csv(T / f"{method}_settings.csv", index=False)
    winner = scores.loc[scores.median_ari.idxmax()]
    print(method, winner.to_dict())
    for tag, drops in [
        ("all", []),
        ("no18", [18]),
        ("no41", [41]),
        ("neither", [18, 41]),
        ("min1pct", [18, 41]),
    ]:
        x = m.loc[~m.source.isin(drops)]
        labels = pd.read_csv(T / f"{tag}_{method}_labels.csv.gz", index_col="uid")
        xy = pd.read_csv(T / f"{tag}_{method}_map.csv.gz", index_col="uid")
        rank = pd.read_csv(T / f"{tag}_genes.csv")
        assert rank.gene.is_unique and len(rank) == 2000
        dot = pd.read_csv(T / f"{tag}_top30.csv.gz", index_col="uid")
        assert dot.columns.tolist() == rank.gene.tolist()[:30]
        assert (
            x.index.equals(dot.index)
            and x.index.equals(labels.index)
            and x.index.equals(xy.index)
        )
        if tag == "all":
            assert (
                dot.columns.tolist()
                == pd.read_csv(S / "hvg_index.csv").gene[:30].tolist()
            )
        means = dot.groupby(xy.cluster).mean()
        for gene in dot:
            peak = means[gene].idxmax()
            peaks.append(
                {
                    "method": method,
                    "tag": tag,
                    "gene": gene,
                    "cluster": peak,
                    "mean": means.at[peak, gene],
                    "n_detected": (dot[gene] > 0).sum(),
                    "n_outside": (dot.loc[xy.cluster != peak, gene] > 0).sum(),
                }
            )
        assert labels["s0_k15_r1.0"].equals(xy.cluster)
        assert np.isfinite(xy.values).all() and labels.notna().all().all()
        assert x.scvi_0_15_1.eq(2).sum() == 238
        assert x.target.sum() == 211
        prefix = "t" if method == "scvi" else "s"
        for col in labels:
            if not col.startswith(prefix):
                continue
            cell = x.scvi_0_15_1.eq(2)
            lab = labels[col]
            combined = pd.crosstab(lab, x.group)
            shared = lab[cell].value_counts()
            j = shared / (238 + lab.value_counts() - shared)
            chosen = j.idxmax()
            sm = combined.loc[chosen, "SMA"]
            co = combined.loc[chosen, "Con"]
            ratio = (
                (sm / x.group.eq("SMA").sum()) / (co / x.group.eq("Con").sum())
                if co
                else np.inf
            )
            summary.append(
                {
                    "method": method,
                    "tag": tag,
                    "run": col,
                    "clusters": len(combined),
                    "sma_only": (combined.Con == 0).sum(),
                    "ref2_best": chosen,
                    "ref2_size": lab.eq(chosen).sum(),
                    "shared": shared[chosen],
                    "ref2_J": j.max(),
                    "ref2_fold": ratio,
                    "tuned": col.endswith(f"_k{int(winner.k)}_r{winner.res}"),
                }
            )
summary = pd.DataFrame(summary)
assert len(summary) == 450
summary.to_csv(T / "all_runs.csv", index=False, float_format="%.7g")
print(
    summary.groupby(["method", "tag"]).agg(
        n=("run", "size"),
        exclusive=("sma_only", "sum"),
        below=("ref2_J", lambda a: (a < 0.60).sum()),
        Jmin=("ref2_J", "min"),
        foldmin=("ref2_fold", "min"),
    )
)

pd.DataFrame(peaks).to_csv(T / "top30_peaks.csv", index=False)
exclusive = pd.read_csv(T / "exclusive.csv")
assert len(exclusive) == summary.sma_only.sum()
for method in ("scvi", "pca"):
    for row in (
        pd.read_csv(T / f"{method}_persistence.csv").query("source == 2").itertuples()
    ):
        a = summary[(summary.method == method) & (summary.tag == row.tag)]
        assert len(a) == 45 and (a.ref2_J >= 0.60).sum() == row.passing
        assert np.isclose(a.ref2_J.min(), row.j_min)
