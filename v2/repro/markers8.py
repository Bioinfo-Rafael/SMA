"""Report 8: describe fixed report 7 partitions. Never train or change labels."""

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from first6 import sets, state
from prepare import read
from scipy.stats import rankdata
from sklearn.metrics import adjusted_rand_score

H = Path(__file__).resolve().parent
T = H / "tables/eight"
S = H / "tables/seven"
T.mkdir(exist_ok=True, parents=True)
meta = pd.read_csv(H / "tables/first6/selected.csv", index_col="uid")
meta = meta[~meta.source.isin([18, 41])].copy()
methods = ["pca", "scvi"]
for method, ids in [("pca", [10, 0, 7]), ("scvi", [10, 0, 6])]:
    b = pd.read_csv(S / f"neither_{method}_map.csv.gz", index_col="uid")
    z = pd.read_csv(
        S / f"neither_{method}_labels.csv.gz",
        index_col="uid",
        usecols=["uid", "s0_k15_r1.0"],
    )
    assert b.index.equals(meta.index) and b.cluster.equals(z["s0_k15_r1.0"])
    meta[method] = b.cluster
    meta[method + "_side"] = b.cluster.isin(ids)
meta = meta.join(
    pd.read_csv(H / "frozen6/audit.csv.gz", index_col="uid")[
        ["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"]
    ]
)
assert len(meta) == 4087 and meta.index.is_unique
extra = {
    "Neuron": "Rbfox3 Snap25 Syt1",
    "Astrocyte": "Aqp4 Slc1a3 Gfap",
    "Oligodendrocyte": "Mbp Plp1 Mog Mag",
    "OPC": "Pdgfra Cspg4 Vcan",
    "Endothelial": "Cldn5 Pecam1 Kdr",
    "Pericyte": "Pdgfrb Rgs5 Kcnj8",
    "Fibroblast": "Dcn Col1a1 Lum",
    "Schwann": "Mpz Pmp22 Prx",
    "Ependymal": "Foxj1 Pifo Dnah5",
    "Monocyte": "Ccr2 Ly6c2 Lyz2",
    "BAM": "Mrc1 Lyve1 Pf4 Cd163",
    "T and NK": "Cd3d Trac Nkg7",
    "B cell": "Ms4a1 Cd79a Cd79b",
    "Neutrophil": "S100a8 S100a9 Retnlg",
    "Erythroid": "Hba-a1 Hbb-bs Alas2",
    "Platelet": "Gp9 Gp5 Itga2b",
}
extra = {k: v.split() for k, v in extra.items()}
checks = {
    "Resident": ["P2ry12", "Tmem119", "Fcrls", "Siglech", "Gpr34", "Olfml3"],
    "Myeloid": ["Csf1r", "Aif1", "Hexb", "C1qa", "C1qb", "C1qc"],
    "Cycle": ["Mki67", "Top2a", "Cdk1", "Stmn1", "Birc5", "Tubb5"],
    "G2M": ["Mki67", "Top2a", "Cdk1", "Birc5"],
    "Immediate": ["Fos", "Jun", "Egr1", "Atf3", "Dusp1"],
}
paper = {
    "MG-0": ["Cx3cr1", "Trem2", "P2ry12"],
    "MG-2": ["Birc5", "Cdca8", "Stmn1"],
    "MG-4": ["Pf4", "F13a1", "Lyve1"],
    "MG-5": ["S100a11", "S100a6"],
}
panels = {
    "paper": paper,
    "selection": sets,
    "state": state,
    "other": extra,
    "checks": checks,
}


def get_counts():
    a = []
    for r in (
        pd.read_csv(H / "samples.csv", dtype=str)
        .query("study=='GSE208629'")
        .itertuples()
    ):
        x, _ = read(r)
        a.append(x[x.obs_names.isin(meta.index)].copy())
    assert a[0].var_names.equals(a[1].var_names)
    x = ad.concat(a)[meta.index].copy()
    assert x.shape == (4087, 32285) and x.var_names.is_unique
    assert np.array_equal(x.X.sum(1).A1, meta.total_counts)
    return x


def partitions():
    labels = {}
    for method in methods:
        for i in sorted(meta[method].unique()):
            labels[(method, str(i))] = meta[method].eq(i).values
        labels[(method, "side")] = meta[method + "_side"].values
    return labels


def statistics(raw, mask):
    # For each gene compute one set of tie-corrected midranks for every partition.
    n = raw.shape[0]
    sizes = mask.sum(1, keepdims=True)
    rest = n - sizes
    mult = sizes * rest
    a = raw.astype(float).multiply((1e4 / raw.sum(1).A1)[:, None]).tocsr()
    log = a.log1p()

    def split(x):
        obs = (x.T @ mask.T).T
        return obs / sizes, (x.sum(axis=0).A - obs) / rest

    mu, other = split(log)
    pct, pctout = split((raw > 0).astype(float))
    lin, lout = split(a)
    z = np.zeros_like(mu)
    auc = np.zeros_like(mu)
    for start in range(0, log.shape[1], 384):
        s = slice(start, start + 384)
        r = rankdata(log[:, s].toarray(), axis=0)
        r -= (n + 1) / 2
        delta = mask @ r
        sd = np.sqrt(mult * np.square(r).sum(0) / (n * (n - 1)))
        z[:, s] = np.divide(delta, sd, out=np.zeros_like(delta), where=sd > 0)
        auc[:, s] = 0.5 + delta / mult
    return {
        "z": z,
        "AUC": auc,
        "mean": mu,
        "other_mean": other,
        "pct": pct * 100,
        "other_pct": pctout * 100,
        "log2FC": np.log2((lin + 0.01) / (lout + 0.01)),
    }


def run():
    x = get_counts()
    with (T / "panels.json").open("w") as f:
        json.dump(panels, f, indent=2)
        f.write("\n")
    labels = partitions()
    masks = np.asarray(list(labels.values()), float)
    genes = x.var_names
    stats = statistics(x.X, masks)
    ok = x.X.getnnz(axis=0) >= 5
    print("eligible", ok.sum())
    indexes = []
    for i, (key, _) in enumerate(labels.items()):
        good = ok & (stats["z"][i] > 0) & (stats["mean"][i] > stats["other_mean"][i])
        idx = np.flatnonzero(good)
        order = idx[np.argsort(-stats["z"][i, idx], kind="stable")[:100]]
        assert len(order) >= 15
        indexes.append(order)
        print(*key, " ".join(genes[order[:15]]))
    focus = list(
        dict.fromkeys(
            [g for group in panels.values() for v in group.values() for g in v]
        )
    )
    assert set(focus) <= set(genes), set(focus) - set(genes)
    idx = genes.get_indexer(focus)
    det = pd.DataFrame(x.X[:, idx].toarray() > 0, index=meta.index, columns=focus)
    for k, gs in {**extra, **checks}.items():
        meta[k] = det[gs].sum(1)
    meta["resident_plus_myeloid"] = meta.Resident.ge(2) & meta.Myeloid.ge(2)
    meta["any_other"] = meta[list(extra)].ge(2).any(axis=1)
    meta["bilateral"] = meta.resident_plus_myeloid & meta.any_other
    meta["side"] = meta.pca_side & meta.scvi_side
    meta.to_csv(T / "cells.csv.gz", index_label="uid", float_format="%.7g")
    grouped = []
    matrix = []
    findings = []
    all_top = np.unique(np.concatenate([seq[:15] for seq in indexes]))
    marker_idx = np.unique(np.r_[idx, all_top])
    for i, ((method, c), mask) in enumerate(labels.items()):
        for group in ("all", "SMA", "Con"):
            sub = mask if group == "all" else mask & (meta.group == group).values
            m = meta.loc[sub]
            row = {
                "method": method,
                "cluster": c,
                "group": group,
                "n": len(m),
                "sma": m.group.eq("SMA").sum(),
            }
            for col in [
                "total_counts",
                "n_genes_by_counts",
                "pct_counts_mt",
                "doublet_score",
            ]:
                row[col] = m[col].median()
            for col in [*extra, *checks]:
                row[col] = (m[col] >= 2).sum()
            for col in ["resident_plus_myeloid", "any_other", "bilateral"]:
                row[col] = m[col].sum()
            row["resident4"] = m.Resident.ge(4).sum()
            row["resident0"] = m.Resident.eq(0).sum()
            row["no_resident_myeloid"] = ((m.Resident == 0) & (m.Myeloid < 2)).sum()
            grouped.append(row)
        for pick, storage in [(marker_idx, matrix), (indexes[i], findings)]:
            frame = pd.DataFrame({k: v[i, pick] for k, v in stats.items()})
            frame.insert(0, "gene", genes[pick])
            frame.insert(0, "cluster", c)
            frame.insert(0, "method", method)
            if storage is findings:
                frame.insert(2, "rank", np.arange(len(pick)) + 1)
            storage.append(frame)
    pd.DataFrame(grouped).to_csv(T / "identity.csv", index=False, float_format="%.7g")
    dg = pd.concat(findings)
    dg.to_csv(T / "top100.csv", index=False, float_format="%.8g")
    dg[dg["rank"] <= 15].to_csv(T / "top15.csv", index=False, float_format="%.8g")
    pd.concat(matrix).to_csv(T / "expression.csv.gz", index=False, float_format="%.8g")
    pairs = []
    for i, ((method, p), u) in enumerate(labels.items()):
        if method != "pca":
            continue
        for j, ((other, s), v) in enumerate(labels.items()):
            if other != "scvi" or (s == "side") != (p == "side"):
                continue
            a, b = indexes[i], indexes[j]
            hits = [g for g in a[:15] if g in b[:15]]
            common = (u & v).sum()
            pairs.append(
                {
                    "pca": p,
                    "scvi": s,
                    "n_pca": u.sum(),
                    "n_scvi": v.sum(),
                    "shared": common,
                    "shared_sma": (u & v & meta.group.eq("SMA").to_numpy()).sum(),
                    "pca_pct": common / u.sum() * 100,
                    "scvi_pct": common / v.sum() * 100,
                    "jaccard": common / (u | v).sum(),
                    "top15_shared": len(hits),
                    "top100_shared": len(set(a) & set(b)),
                    "genes": " ".join(genes[hits]),
                }
            )
    pd.DataFrame(pairs).to_csv(T / "pairs.csv", index=False, float_format="%.7g")
    print("ARI", adjusted_rand_score(meta.pca, meta.scvi))


if __name__ == "__main__":
    run()
