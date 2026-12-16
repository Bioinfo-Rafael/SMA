"""Fixed cluster markers and cluster-independent exploratory states, report 9."""

import numpy as np
import pandas as pd
from dam8 import genes as requested
from markers8 import H, S, T, get_counts
from prepare import read
from sklearn.neighbors import NearestNeighbors

out = H / "tables/nine"
out.mkdir(exist_ok=True)
m = pd.read_csv(T / "cells.csv.gz", index_col="uid")
a = get_counts()[m.index].copy()
assert a.obs_names.is_unique and (a.obs.group == m.group).all()
assert np.array_equal(a.X.sum(1).A1, m.total_counts)
genes = a.var_names
x = a.X
y = x.astype(float).multiply((1e4 / m.total_counts.values)[:, None]).tocsr().log1p()
s = m.group.eq("SMA")
resident = m.resident_plus_myeloid
cycling = m.G2M.ge(2)
base = resident & ~cycling
allcells = m.group.notna()
assert (len(m), s.sum(), resident.sum(), base.sum()) == (4087, 2467, 3500, 3145)
tri = "C5ar1 Cxcl2 Il1b"
home = "P2ry12 Tmem119 Cx3cr1 Sall1"
late = "Lpl Cst7 Gpnmb Itgax"
stress = "Fos Jun Hspa1a Dusp1 Ccl3 Ccl4"
panel = list(
    dict.fromkeys(
        requested
        + (
            tri
            + " "
            + late
            + " "
            + stress
            + " Cd14 Nlrp3 Cd83 Il1a Tnf C3ar1 Axl Cd9 Spp1 Lgals1 Sparc Csf1r Crybb1 Xist Hba-a1 Hbb-bs Foxj1 Pifo Dynlrb2 Mki67 Top2a Cdk1 Birc5 Cxcl10 Rcan1"
        ).split()
    )
)
assert not set(panel) - set(genes)
counts = a[:, panel].to_df().astype(int)


def save(rows, name):
    pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False, float_format="%.8g")


def flags(c):
    def hit(g, k):
        return c[g.split()].gt(0).sum(1).ge(k)

    q = hit(tri, 3)
    h = hit(home, 3)
    d = hit(late, 1)
    return pd.DataFrame(
        {
            "triple": q,
            "triple_home": q & h,
            "triple_home_no4": q & h & ~d,
            "all5": q & hit("Cd14 Nlrp3", 2),
            "Cd14_Nlrp3_C5ar1": hit("Cd14 Nlrp3 C5ar1", 3),
            "Cxcl10_Cxcl2_Il1b": hit("Cxcl10 Cxcl2 Il1b", 3),
            "Cxcl2_Il1b": hit("Cxcl2 Il1b", 2),
            "C5ar1": hit("C5ar1", 1),
            "triple_ge2": c[tri.split()].ge(2).all(axis=1),
            "home": h,
            "late_any": d,
            "late2": hit(late, 2),
            "Spp1_plus_late": hit("Spp1", 1) & d,
            "triple_late": q & d,
            "triple_no4": q & ~d,
            "cilia": hit("Foxj1 Pifo Dynlrb2", 2),
            "stress4": hit(stress, 4),
            "Crybb1": hit("Crybb1", 1),
            "C1q_Sparc": hit("C1qa C1qb C1qc Sparc", 4),
        }
    )


f = flags(counts)
assert f.triple.sum() == 428
stress_log = np.log1p(counts[stress.split()].div(m.total_counts, axis=0) * 1e4).mean(1)
depth = pd.cut(
    m.total_counts, [0, 1500, 2000, 3000, 5000, 8000, 12000, np.inf], right=False
)
bins = depth.cat.codes
combo = bins * 5 + pd.qcut(stress_log, 5, labels=False)
rows = []
for scope, pop in {
    "all": allcells,
    "resident_noncycling": base,
    "strict": base & m.Resident.ge(4),
    "low_stress": base & ~f.stress4,
    "high_stress": base & f.stress4,
    "no31": base & m.source.ne(31),
    "no_mixed": base & ~m.any_other,
    "no_cycle_hits": resident & m.G2M.eq(0),
    "cycling": resident & cycling,
}.items():
    for rule, key in [
        ("raw", bins * 0),
        ("UMI", bins),
        ("UMI_stress", combo),
        ("UMI_Xist", bins * 2 + counts.Xist.gt(0)),
    ]:
        ct = pd.crosstab(key[pop], s[pop])
        keep = pop & key.isin(ct.index[ct.min(axis=1) >= 5])
        freq = key[keep].value_counts(normalize=True)
        vals = {}
        for label, mask in [("SMA", s), ("Con", ~s)]:
            idx = mask & keep
            vals[label] = f[idx].groupby(key[idx]).mean().mul(freq, axis=0).sum()
            vals[label + "_n"] = f[idx].sum()
            vals[label + "_total"] = idx.sum()
        df = pd.DataFrame(vals)
        df["ratio"] = df.SMA / df.Con.replace(0, np.nan)
        rows.extend(
            df.rename_axis("state")
            .reset_index()
            .assign(scope=scope, adjust=rule)
            .to_dict("records")
        )
save(rows, "frequencies")

# For each cell in a target, average five other cells from the same library.
v = np.c_[np.log(m.total_counts) / 0.1, m.pct_counts_mt / 2]


def match(z, pop):
    part = []
    ctrl = []
    for group in (s, ~s):
        r = np.flatnonzero(~z & group & pop)
        t = np.flatnonzero(z & group & pop)
        if len(r) < 5 or not len(t):
            continue
        dist, ix = (
            NearestNeighbors(n_neighbors=5, algorithm="kd_tree")
            .fit(v[r])
            .kneighbors(v[t])
        )
        keep = dist[:, -1] <= 1.5
        part.extend(t[keep])
        ctrl.extend(r[ix[keep]].flatten())
    return np.array(part, dtype=int), np.array(ctrl, dtype=int)


def cluster(method, i):
    return m[method].eq(i)


targets = {
    f"{method}{k}": cluster(method, k)
    for method in ["scvi", "pca"]
    for k in sorted(m[method].unique())
}
targets.update(
    {
        "p5_s7": m.pca.eq(5) & m.scvi.eq(7),
        "p5_s8": m.pca.eq(5) & m.scvi.eq(8),
        "p5_s1": m.pca.eq(5) & m.scvi.eq(1),
        "p5_remaining": m.pca.eq(5) & ~m.scvi.isin([7, 8, 1]),
        "p8_s1": m.pca.eq(8) & m.scvi.eq(1),
        "triple": f.triple,
        "s1_except_p8": m.scvi.eq(1) & m.pca.ne(8),
    }
)
summary = []
markers = []
profile = []
for name, z in targets.items():
    pop = resident & cycling if name in ["scvi3", "scvi6", "pca11", "pca7"] else base
    i, r = match(z, pop)
    assert len(r) == 5 * len(i) and len(i) > 0
    meta = dict(
        target=name,
        n=z.sum(),
        SMA=(z & s).sum(),
        Con=(z & ~s).sum(),
        ratio=z[s].mean() / z[~s].mean() if z[~s].any() else None,
        resident=(z & resident).sum(),
        cycling=(z & cycling).sum(),
        noncycle_resident=(z & base).sum(),
        **{k + "_n": w[z].sum() for k, w in f.items()},
        median_umi=m.total_counts[z].median(),
        population="cycling" if pop is not base else "noncycling",
        eligible=(z & pop).sum(),
        matched=len(i),
        unique_refs=len(set(r)),
        max_reuse=np.bincount(r).max(),
        meanUMI=m.total_counts.iloc[i].mean(),
        refUMI=m.total_counts.iloc[r].mean(),
        meanMT=m.pct_counts_mt.iloc[i].mean(),
        refMT=m.pct_counts_mt.iloc[r].mean(),
    )
    summary.append(meta)
    mu = y[i].mean(axis=0).A1
    ref = y[r].mean(axis=0).A1
    delta = mu - ref
    order = np.argsort(-delta, kind="stable")
    idx = genes.get_indexer(panel)
    for rk, k in enumerate(order[:50], 1):
        markers.append(
            {
                "target": name,
                "rank": rk,
                "gene": genes[k],
                "delta": delta[k],
                "mean": mu[k],
                "reference": ref[k],
            }
        )
    for gene, k in zip(panel, idx):
        profile.append(
            {
                "target": name,
                "gene": gene,
                "n": z.sum(),
                "detected": counts.loc[z, gene].gt(0).sum(),
                "pct": 100 * counts.loc[z, gene].gt(0).mean(),
                "raw_delta": y[z.values, k].mean() - y[~z.values, k].mean(),
                "matched_mean": mu[k],
                "matched_ref": ref[k],
                "matched_delta": delta[k],
            }
        )
save(summary, "targets")
save(markers, "matched_top50")
save(profile, "profiles")

# Survey whether the signature is concentrated in one stable partition.
runs = []
for method in ["pca", "scvi"]:
    labels = pd.read_csv(S / f"neither_{method}_labels.csv.gz", index_col="uid").loc[
        m.index
    ]
    assert (labels["s0_k15_r1.0"] == m[method]).all()
    for key in labels.columns:
        n = labels[key].value_counts()
        overlap = (
            labels.loc[f.triple, key].value_counts().reindex(n.index, fill_value=0)
        )
        j = overlap / (n + f.triple.sum() - overlap)
        k = j.idxmax()
        runs.append(
            {
                "method": method,
                "run": key,
                "best_cluster": k,
                "n": n[k],
                "overlap": overlap[k],
                "J": j[k],
                "largest_share": overlap.max() / f.triple.sum(),
            }
        )
assert len(runs) == 135
save(runs, "partitions")

# External ALS series, same candidate IDs as report 8. Keep sample denominators.
ids = pd.read_csv(T / "dam/legacy_labels.csv.gz", index_col="uid").index
samples = []
for row in pd.read_csv(H / "samples.csv", dtype=str).itertuples():
    if row.study == "GSE287569":
        ref, _ = read(row)
        b = ref[ref.obs_names.isin(ids)]
        assert b.n_obs and b.obs_names.is_unique
        cells = b[:, panel].to_df()
        total = b.X.sum(1).A1
    else:
        cells = counts[m.group == row.group]
        total = m.loc[cells.index, "total_counts"].values
    for key, val in flags(cells).items():
        samples.append(
            {
                "study": row.study,
                "group": row.group,
                "gsm": row.gsm,
                "n": len(cells),
                "median_umi": np.median(total),
                "state": key,
                "detected": val.sum(),
                "pct": val.mean() * 100,
            }
        )
assert sum(u["n"] for u in samples if u["state"] == "triple") == 4087 + 3542
save(samples, "samples")

# Fixed marginal expectation when C5ar1 labels are permuted within strata.
rows = []
for scope, pop in [("all", allcells), ("resident_noncycling", base)]:
    for name, st in [
        ("library", 0 * bins),
        ("library_depth", bins),
        ("library_depth_stress", combo),
    ]:
        for group in ["SMA", "Con"]:
            data = f.loc[pop & m.group.eq(group)]
            strata = data.groupby(st.loc[data.index])
            expected = (strata.C5ar1.sum() * strata.Cxcl2_Il1b.mean()).sum()
            observed = data.triple.sum()
            rows.append(
                {
                    "scope": scope,
                    "strata": name,
                    "group": group,
                    "n": len(data),
                    "observed": observed,
                    "expected": expected,
                    "observed_over_expected": observed / expected,
                }
            )
save(rows, "coexpression")

# Two descriptions of inflammatory cells, within the pooled PCA 5 partition.
direct = []
for lhs, rhs in [("p5_s7", "p5_s8"), ("p5_s8", "p5_s7")]:
    i, r = match(targets[lhs], base & (targets[lhs] | targets[rhs]))
    idx = genes.get_indexer(panel)
    mu = y[i][:, idx].mean(0).A1
    ref = y[r][:, idx].mean(0).A1
    for g, u, w in zip(panel, mu, ref):
        direct.append(
            {
                "target": lhs,
                "other": rhs,
                "matched": len(i),
                "unique_refs": len(set(r)),
                "max_reuse": np.bincount(r).max(),
                "gene": g,
                "delta": u - w,
                "mean": u,
                "reference": w,
            }
        )
save(direct, "direct")


# Check intersections after matching each parent independently by maximum Jaccard.
def remap(labels, target):
    overlap = (
        labels[target].value_counts().reindex(labels.value_counts().index, fill_value=0)
    )
    return labels.eq(
        (overlap / (target.sum() + labels.value_counts() - overlap)).idxmax()
    )


ps, ss = [
    pd.read_csv(S / f"neither_{k}_labels.csv.gz", index_col="uid").loc[m.index]
    for k in ["pca", "scvi"]
]
assert set(ps) < set(ss) and len(ps.columns) == 45 and len(ss.columns) == 90
assert ss["s0_k15_r1.0"].equals(ss["t0_k15_r1.0"])
recovery = []
for run in ss:
    p5 = remap(ps["s" + run[1:]], m.pca.eq(5))
    for k in [1, 7, 8]:
        name = f"p5_s{k}"
        original = targets[name]
        found = p5 & remap(ss[run], m.scvi.eq(k))
        recovery.append(
            {
                "target": name,
                "run": run,
                "n": found.sum(),
                "sma": (found & s).sum(),
                "con": (found & ~s).sum(),
                "retained": (found & original).sum(),
                "J": (found & original).sum() / (found | original).sum(),
            }
        )
save(recovery, "intersections")
