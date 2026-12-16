"""Why the three second-pass clusters entered the analysis. Use saved ID-level scores."""

from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
F = H / "frozen6/first6"
S = H / "tables/first6"
T = H / "tables/seven"
T.mkdir(exist_ok=True, parents=True)
sel = pd.read_csv(S / "selected.csv", index_col="uid")
first = pd.read_csv(F / "first_labels.csv.gz", index_col="uid").r3s0
scores = pd.read_csv(F / "scores.csv.gz", index_col="uid")
z = (scores - scores.mean()) / scores.std(ddof=0)
ref = sel.scvi_0_15_1
avg = z.groupby(first).mean()
keep = avg.ge(1).sum(axis=1).ge(2) | avg.ge(2).any(axis=1)
assert first.index[first.isin(avg.index[keep])].equals(sel.index)
assert (first.loc[sel.index] == sel.source).all()
assert np.allclose(
    avg, pd.read_csv(S / "initial.csv", index_col=0)[avg.columns], atol=1e-5
)
audit = pd.read_csv(H / "frozen6/audit.csv.gz", index_col="uid").loc[sel.index]
markers = pd.read_csv(F / "maps/markers.csv.gz", index_col="uid").loc[sel.index]
rank = pd.read_csv(S / "hvg_index.csv").head(30).gene
with np.load(F / "maps/expression.npz") as saved:
    x = pd.DataFrame(saved["x"], index=saved["uid"], columns=saved["genes"]).loc[
        sel.index, rank
    ]
mean = x.groupby(ref).mean()
det = x.gt(0).groupby(ref).sum()
summary = pd.DataFrame(
    {
        "max_cluster": mean.idxmax(),
        "max_mean": mean.max(),
        "n16": det.loc[16],
        "n_other": det.drop(16).sum(),
        "n_detected": det.sum(),
    }
)
summary["share16"] = summary.n16 / summary.n_detected
summary.to_csv(T / "top30_origin.csv", index_label="gene")
print(summary.groupby("max_cluster").size())
print(summary.query("max_cluster==16")[["n_other", "share16"]].describe())
m = ref.isin([13, 16, 17])
results = []
for stage, labels in [("first", sel.source), ("scvi", ref)]:
    for k in sorted(labels.unique()):
        mask = labels == k
        ix = labels.index[mask]
        results.append(
            dict(
                stage=stage,
                cluster=k,
                n=len(ix),
                sma=sel.loc[ix].group.eq("SMA").sum(),
                old=sel.old[mask].sum(),
                from41=(sel.source[mask] == 41).sum(),
                from18=(sel.source[mask] == 18).sum(),
                suspect=m[mask].sum(),
                UMI=audit.loc[ix].total_counts.median(),
                **z.loc[ix].mean(),
                **{"pct_" + g: r for g, r in markers.loc[ix].gt(0).mean().items()},
            )
        )
out = pd.DataFrame(results)
out.to_csv(T / "origin.csv", index=False, float_format="%.7g")
print(
    out.query(
        "stage=='scvi' and cluster in [2,9,13,15,16,17] or stage=='first' and cluster in [18,41]"
    )
    .iloc[:, :14]
    .round(2)
    .to_string(index=False)
)
print(
    out.query("stage=='scvi' and cluster in [2,9,13,15,16,17]")[
        ["cluster"]
        + [
            "pct_" + g
            for g in [
                "P2ry12",
                "Fcrls",
                "Tmem119",
                "S100a8",
                "S100a9",
                "Ms4a7",
                "Lyz2",
                "Pf4",
                "Ccr2",
            ]
        ]
    ].round(3)
)
