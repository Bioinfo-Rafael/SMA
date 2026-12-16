"""Check depth, annotation conflicts and the stability of the actual report 7 clusters."""

import numpy as np
import pandas as pd
import scanpy as sc
from markers8 import S, T, extra, get_counts, methods, paper, partitions, statistics
from scipy.stats import mannwhitneyu

m = pd.read_csv(T / "cells.csv.gz", index_col="uid")
x = get_counts()
assert m.index.equals(x.obs_names)
mask = partitions()
top = pd.read_csv(T / "top15.csv")
focus = [
    "Alas2",
    "Gypa",
    "Slc4a1",
    "Isg20",
    "Rsad2",
    "Xist",
    "Ddx3y",
    "Eif2s3y",
    "Kdm5d",
    "Uty",
    "P2ry12",
    "Fcrls",
    "Mki67",
    "Birc5",
    "Top2a",
    "Lgals1",
    "Dusp1",
    "Apoe",
    "Trem2",
    "Tyrobp",
    "C1qa",
    "Il1b",
    "Cxcl2",
    "Spp1",
    "Ccl4",
    "Ccl3",
    "Junb",
    "Nfkbia",
    "Sparc",
    "Ubc",
    "Fabp7",
    "Dbi",
    "Ptn",
    "Mrc1",
    "Lyve1",
    "Pf4",
    "Ccr2",
    "Ly6c2",
    "Csf1r",
    "C1qb",
    "Tmem119",
    "Pdgfra",
    "Cspg4",
    "Aqp4",
    "Slc1a3",
    "Foxj1",
    "Pifo",
]
g = x[:, focus].to_df()
for name, genes in paper.items():
    g[name] = (x[:, genes].X > 0).sum(axis=1).A1 >= 2
g["cxcl2_il1b"] = (g.Cxcl2 > 0) & (g.Il1b > 0)
g["Y_mixed_Xist"] = (g.Xist > 0) & (g[["Ddx3y", "Eif2s3y", "Kdm5d", "Uty"]] > 0).any(
    axis=1
)
g["resident_split"] = m.Resident.ge(2)
g["resident4_G2M"] = m.Resident.ge(4) & m.G2M.ge(2)
g["resident_G2M_no31"] = m.resident_plus_myeloid & m.G2M.ge(2) & m.source.ne(31)
g["G2Mplus"] = m.G2M.ge(3)
g["ery2"] = (g[["Alas2", "Gypa", "Slc4a1"]] > 0).sum(1) >= 2
g["Y"] = (g[["Ddx3y", "Eif2s3y", "Kdm5d", "Uty"]] > 0).any(axis=1)
g["Fcrls_and_Mki67"] = (g.Fcrls > 0) & (g.Mki67 > 0)
g["Fcrls_and_Birc5"] = (g.Fcrls > 0) & (g.Birc5 > 0)
g["resident_G2M"] = m.resident_plus_myeloid & (m.G2M >= 2)
g["resident_Cycle"] = m.resident_plus_myeloid & (m.Cycle >= 2)
for k in extra:
    g["resident_" + k] = m.resident_plus_myeloid & (m[k] >= 2)
for k in ["Mki67", "Alas2", "Gypa", "Slc4a1", "Cxcl2", "Il1b", "Xist", "Isg20", "Ccl4"]:
    g["resident_" + k] = m.resident_plus_myeloid & (g[k] > 0)
diag = {**mask}
for key, val in [
    ("all", np.ones(len(m), bool)),
    ("P8_S1", (m.pca == 8) & (m.scvi == 1)),
    ("P8_S11", (m.pca == 8) & (m.scvi == 11)),
    ("P8_not_S11", (m.pca == 8) & (m.scvi != 11)),
    ("P11_S3", (m.pca == 11) & (m.scvi == 3)),
    ("P7_S6", (m.pca == 7) & (m.scvi == 6)),
    ("P5_S7", (m.pca == 5) & (m.scvi == 7)),
    ("P5_S8", (m.pca == 5) & (m.scvi == 8)),
    ("S1_not_P8", (m.pca != 8) & (m.scvi == 1)),
    ("initial0", m.source == 0),
    ("initial31", m.source == 31),
]:
    diag[("subset", key)] = np.array(val)
for method in methods:
    diag[method, "rest"] = ~mask[method, "side"]
rows = []
for (method, c), ix in diag.items():
    for group in ["all", "SMA", "Con"]:
        hit = ix if group == "all" else ix & m.group.eq(group).values
        v = m.loc[hit]
        rows.append(
            {
                "method": method,
                "cluster": c,
                "group": group,
                "n": len(v),
                "sma": v.group.eq("SMA").sum(),
                "from0": v.source.eq(0).sum(),
                "from31": v.source.eq(31).sum(),
                "UMI": v.total_counts.median(),
                "genes": v.n_genes_by_counts.median(),
                "mt_pct": v.pct_counts_mt.median(),
                "doublet": v.doublet_score.median(),
                "resident": v.resident_plus_myeloid.sum(),
                "G2M": v.G2M.ge(2).sum(),
                "resident4": v.Resident.ge(4).sum(),
                **g.loc[hit].gt(0).sum().to_dict(),
            }
        )
pd.DataFrame(rows).to_csv(T / "diagnostics.csv", index=False, float_format="%.7g")
# Fixed labels, descriptive direct standardisation over pooled UMI strata.
bins = [1000, 1500, 2000, 3000, 5000, 8000, 12000, np.inf]
q = pd.cut(m.total_counts, bins, right=False)
layers = []
adjusted = []
for (method, c), ix in mask.items():
    rates = []
    for band in q.cat.categories:
        hit = q.eq(band).values
        s = hit & m.group.eq("SMA").values
        a = hit & m.group.eq("Con").values
        assert min(s.sum(), a.sum()) > 0
        count = (ix & s).sum(), (ix & a).sum()
        layers.append(
            {
                "method": method,
                "cluster": c,
                "bin": str(band),
                "sma_n": s.sum(),
                "con_n": a.sum(),
                "sma": count[0],
                "con": count[1],
            }
        )
        rates.append(np.array([count[0] / s.sum(), count[1] / a.sum()]) * hit.mean())
    v = np.sum(rates, axis=0)
    adjusted.append(
        {
            "method": method,
            "cluster": c,
            "sma_pct": v[0] * 100,
            "con_pct": v[1] * 100,
            "fold": v[0] / v[1],
        }
    )
pd.DataFrame(layers).to_csv(T / "umi_strata.csv", index=False)
pd.DataFrame(adjusted).to_csv(
    T / "umi_standardized.csv", index=False, float_format="%.7g"
)

# Check every baseline cluster against 44 other runs, using the same input and no relabeling.
rows = []
for method in methods:
    df = pd.read_csv(S / f"neither_{method}_labels.csv.gz", index_col="uid")
    assert df.index.equals(m.index)
    prefix = "s" if method == "pca" else "t"
    for c in sorted(m[method].unique()):
        ix = m[method].eq(c).values
        other = []
        for col in df:
            if not col.startswith(prefix) or col == prefix + "0_k15_r1.0":
                continue
            y = df[col].values
            sizes = np.bincount(y)
            shared = np.bincount(y[ix], minlength=len(sizes))
            j = shared / (ix.sum() + sizes - shared)
            other.append(j.max())
        assert len(other) == 44
        rows.append(
            {
                "method": method,
                "cluster": c,
                "n": ix.sum(),
                "J_min": min(other),
                "J_median": np.median(other),
                "J_ge_0.6": sum(v >= 0.6 for v in other),
            }
        )
pd.DataFrame(rows).to_csv(T / "stability.csv", index=False, float_format="%.7g")
# Cross-check a rank statistic for each comparison against an independent implementation.
n = x.n_obs
for key, ix in mask.items():
    r = top[(top.method == key[0]) & (top.cluster == key[1])].iloc[0]
    vals = x[:, r.gene].X.toarray().ravel() / m.total_counts.to_numpy()
    u = mannwhitneyu(
        vals[ix],
        vals[~ix],
        alternative="greater",
        method="asymptotic",
        use_continuity=False,
    )
    assert np.isclose(u.statistic / (ix.sum() * (~ix).sum()), r.AUC, atol=1e-6)

# Re-rank with the original cluster assignments under each diagnostic scenario.
trials = []


def compare(key, X, cells):
    valid = X.getnnz(axis=0) >= 5
    feat = x.var_names
    test = {k: v[cells] for k, v in mask.items() if v[cells].any()}
    metrics = statistics(X, np.asarray(list(test.values()), float))
    for i, (k, ix) in enumerate(test.items()):
        keep = (
            valid
            & (metrics["z"][i] > 0)
            & (metrics["mean"][i] > metrics["other_mean"][i])
        )
        ids = np.flatnonzero(keep)
        seq = ids[np.argsort(-metrics["z"][i, ids], kind="stable")[:15]]
        orig = top[(top.method == k[0]) & (top.cluster == k[1])].gene
        trials.append(
            {
                "scenario": key,
                "method": k[0],
                "cluster": k[1],
                "n": ix.sum(),
                "n_rest": len(ix) - ix.sum(),
                "shared": len(set(orig) & set(feat[seq])),
                "genes": " ".join(feat[seq]),
            }
        )


for key, cells in [
    ("no_scvi11", m.scvi.ne(11).values),
    ("SMA", m.group.eq("SMA").values),
    ("Con", m.group.eq("Con").values),
]:
    compare(key, x.X[cells], cells)
for seed in range(3):
    y = x.copy()
    sc.pp.downsample_counts(y, counts_per_cell=1000, random_state=seed)
    assert np.all(y.X.sum(1).A1 == 1000)
    compare(f"depth{seed}", y.X, np.ones(len(m), bool))
pd.DataFrame(trials).to_csv(T / "sensitivity.csv", index=False)

# Alternate denominators for the same cell IDs, no new clusters, no model training.
results = []
for method in methods:
    side = m[method + "_side"]
    for c in sorted(m[method].unique()):
        hit = m[method].eq(c)
        for rule, eligible in [
            ("all", m.total_counts.gt(0)),
            ("within_partition", side == side[hit].iloc[0]),
            ("resident", m.resident_plus_myeloid),
            ("resident4", m.Resident.ge(4) & m.Myeloid.ge(2)),
            ("resident_no31", m.resident_plus_myeloid & m.source.ne(31)),
        ]:
            assert rule != "within_partition" or eligible[hit].all()
            ns = [(eligible & (m.group == g)).sum() for g in ["SMA", "Con"]]
            k = [(eligible & hit & (m.group == g)).sum() for g in ["SMA", "Con"]]
            ratio = (k[0] / ns[0]) / (k[1] / ns[1]) if k[1] else np.nan
            results.append(
                {
                    "method": method,
                    "cluster": c,
                    "reference": rule,
                    "sma": k[0],
                    "sma_total": ns[0],
                    "control": k[1],
                    "control_total": ns[1],
                    "fold": ratio,
                }
            )
pd.DataFrame(results).to_csv(T / "denominators.csv", index=False, float_format="%.7g")
