import anndata as ad
import pandas as pd
import numpy as np
import scanpy as sc
from prepare import read, HERE, OUT, PANELS, GENES
from discover import graph
from replay import leiden

D = OUT / "first6"
T = D / "tables"
sets = dict(
    Microglia="P2ry12 Tmem119 Cx3cr1 Hexb Aif1 Sall1 Csf1r",
    Identity="Hexb Fcrls Olfml3 Gpr34 P2ry13 Siglech Slc2a5 Csf1r",
    Macrophage="Lyz2 Cd68 Adgre1 Itgam C1qa C1qb C1qc Apoe",
    Peripheral="Ccr2 Ly6c2 Lyz2 S100a8 S100a9 Ms4a7 Fcgr1 Mrc1 Lyve1 Pf4 Cd163",
)
sets = {k: v.split() for k, v in sets.items()}
state = {k: PANELS[k] for k in ["homeostatic", "DAM", "complement", "followup"]}
exclude = set(
    GENES
    + sum(sets.values(), [])
    + ["Smn1", "Xist", "Ddx3y", "Eif2s3y", "Kdm5d", "Uty"]
)


def norm(a):
    b = a.copy()
    sc.pp.normalize_total(b, target_sum=10000)
    sc.pp.log1p(b)
    return b


def features(b):
    keep = (
        (~b.var_names.str.startswith(("mt-", "Rps", "Rpl", "Hba-", "Hbb-")))
        & ~b.var_names.isin(exclude)
        & (b.X.getnnz(axis=0) >= 5)
    )
    y = b[:, keep].copy()
    sc.pp.highly_variable_genes(y, n_top_genes=2000, flavor="seurat")
    return y[:, y.var.highly_variable].copy()


def scores(b, panels):
    for name, genes in panels.items():
        assert set(genes) <= set(b.var_names)
        sc.tl.score_genes(b, genes, score_name=name, random_state=0, use_raw=False)
    return b.obs[list(panels)].copy()


def first():
    T.mkdir(exist_ok=True, parents=True)
    audit = pd.read_csv(OUT / "audit.csv.gz", index_col="uid")
    parts = []
    for r in (
        pd.read_csv(HERE / "samples.csv", dtype=str)
        .query("study=='GSE208629'")
        .itertuples()
    ):
        a, _ = read(r)
        m = audit.loc[a.obs_names]
        assert np.array_equal(a.X.sum(1).A1, m.total_counts)
        parts.append(a[(m.qc & m.predicted_doublet.eq(False)).values].copy())
    assert parts[0].var_names.equals(parts[1].var_names)
    raw = ad.concat(parts)
    assert raw.n_obs == 27397
    print(raw.shape)
    raw.obs = pd.DataFrame(index=raw.obs_names)
    b = norm(raw)
    y = features(b)
    print(y.shape)
    sc.pp.pca(y, n_comps=30, random_state=0, svd_solver="arpack")
    graph(y, 30, 15, 0)
    s = scores(b, sets)
    z = (s - s.mean()) / s.std(ddof=0)
    s.to_csv(D / "scores.csv.gz", index_label="uid")
    labs = {}
    tabs = []
    for res, seed in [(3, i) for i in range(5)] + [(2, 0), (4, 0)]:
        key = f"r{res}s{seed}"
        lab = leiden(y, res, seed)
        labs[key] = lab
        avg = z.groupby(lab).mean()
        ok = (avg.ge(1).sum(axis=1) >= 2) | avg.ge(2).any(axis=1)
        tab = avg.assign(run=key, n=z.groupby(lab).size(), selected=ok)
        tabs.append(tab)
        if key == "r3s0":
            mask = np.isin(lab, avg.index[ok])
            print(tab[ok], mask.sum())
            raw[mask].copy().write_h5ad(D / "selected.h5ad")
            sc.tl.rank_genes_groups(
                make_groups(b, lab),
                "cluster",
                method="t-test",
                n_genes=15,
                use_raw=False,
            )
            sc.get.rank_genes_groups_df(b, group=None).to_csv(
                T / "first_deg.csv", index=False
            )
            marker = b[:, sorted(set(sum(sets.values(), [])))].to_df()
            for val, name in [(marker, "mean"), (marker.gt(0), "detection")]:
                val.groupby(lab).mean().to_csv(
                    T / f"first_{name}.csv", index_label="cluster"
                )
    (T / "first.genes").write_text("\n".join(y.var_names) + "\n")
    pd.concat(tabs).to_csv(T / "first.csv", index_label="cluster")
    pd.DataFrame(labs, index=b.obs_names).to_csv(
        D / "first_labels.csv.gz", index_label="uid"
    )


def make_groups(b, lab):
    b.obs["cluster"] = pd.Categorical(lab.astype(str))
    return b


if __name__ == "__main__":
    first()
