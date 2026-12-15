"""Find worst cases and distinguish fragmentation from absorption by larger clusters."""

from pathlib import Path
import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
T = H / "tables/first6"
D = H.parent / "results/repro/first6"
z = pd.read_csv(D / "second_labels.csv.gz", index_col="uid")
grid = pd.read_csv(D / "grid6.csv.gz", index_col="uid").loc[z.index]
group = pd.read_csv(T / "selected.csv", index_col="uid").loc[z.index, "group"].eq("SMA")
rows = []
for m in ["pca", "scvi"]:
    base = z[f"{m}_0_15_1"]
    for label, assignment in pd.concat([z, grid], axis=1).items():
        model, a, k, r = label.split("_")
        if model != m and not (m == "pca" and model == "scaled"):
            continue
        if int(a) < 10:
            if (a, k, r) == ("0", "15", "1"):
                continue
            kind = "seed" if int(a) else "settings"
        else:
            if (a, k, r) == ("30", "15", "1.0") and model == m:
                assert assignment.equals(base)
                continue
            kind = "scaled" if model == "scaled" else "extended"
        tab = pd.crosstab(base, assignment)
        n = tab.sum(axis=0)
        for c, counts in tab.iterrows():
            size = counts.sum()
            jac = counts / (size + n - counts)
            best = jac.idxmax()
            cells = assignment == best
            rows.append(
                dict(
                    method=m,
                    cluster=c,
                    series=kind,
                    run=label,
                    j=jac[best],
                    n=size,
                    match=best,
                    match_n=n[best],
                    shared=counts[best],
                    recall=counts[best] / size,
                    precision=counts[best] / n[best],
                    sma=cells[group].sum(),
                    control=cells[~group].sum(),
                    parts=int((counts > 0).sum()),
                )
            )
d = pd.DataFrame(rows)
assert len(d) == (12 + 26) * 34 + 27 * 16
d.to_csv(T / "stability_trials.csv", index=False, float_format="%.7g")
result = []
for keys, b in d.groupby(["method", "cluster", "series"]):
    worst = b.loc[b.j.idxmin()]
    result.append(
        dict(
            method=keys[0],
            cluster=keys[1],
            series=keys[2],
            n_runs=len(b),
            below_060=(b.j < 0.60).sum(),
            median=b.j.median(),
            minimum=worst.j,
            worst=worst.run,
            n=worst.n,
            match_n=worst.match_n,
            shared=worst.shared,
        )
    )
s = pd.DataFrame(result)
s.to_csv(T / "stability_summary.csv", index=False, float_format="%.7g")
print(
    s.query(
        '(method=="pca" and cluster in [8,9,11]) or (method=="scvi" and cluster in [2,3,9,12])'
    )
    .round(3)
    .to_string(index=False)
)
print(s.assign(any_fail=s.below_060 > 0).groupby(["method", "series"]).any_fail.sum())
for m in ("pca", "scvi"):
    a = grid.filter(regex="^scvi_" if m == "scvi" else "^(pca|scaled)_")
    base = z[m + "_0_15_1"]
    parts = []
    for label, v in a.items():
        tab = pd.crosstab(base, v)
        for i, j in zip(*np.nonzero(tab.values)):
            inter = (base == tab.index[i]) & (v == tab.columns[j])
            parts.append(
                dict(
                    run=label,
                    reference=tab.index[i],
                    match=tab.columns[j],
                    shared=inter.sum(),
                    shared_sma=group[inter].sum(),
                    match_n=tab.iloc[:, j].sum(),
                )
            )
    pd.DataFrame(parts).to_csv(T / f"{m}_grid_membership.csv", index=False)
    d[d.method == m].to_csv(T / f"{m}_stability.csv", index=False, float_format="%.7g")
