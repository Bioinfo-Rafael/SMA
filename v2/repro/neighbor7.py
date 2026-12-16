"""Check initial full-cell neighborhood purity before the display embedding."""

import scanpy as sc
from first6 import graph, leiden
from fit7 import HERE, S, T, ad, meta, norm, np, pd, read
from sklearn.metrics import adjusted_rand_score
from sklearn.neighbors import NearestNeighbors

f = pd.read_csv(HERE / "frozen6/first6/first_labels.csv.gz", index_col="uid").r3s0
parts = []
for r in (
    pd.read_csv(HERE / "samples.csv", dtype=str)
    .query("study=='GSE208629'")
    .itertuples()
):
    a, _ = read(r)
    parts.append(a[a.obs_names.isin(f.index)].copy())
a = ad.concat(parts)
assert a.obs_names.equals(f.index)
y = norm(a)[:, (S / "first.genes").read_text().splitlines()].copy()
sc.pp.pca(y, n_comps=30, random_state=0, svd_solver="arpack")
graph(y, 30, 15, 0)
ari = adjusted_rand_score(f, leiden(y, 3, 0))
print("recomputed first labels ARI", ari)
idx = f.index.get_indexer(meta.index)
assert idx.min() >= 0


def summarize(matrix):
    out = []
    for k in sorted(meta.scvi_0_15_1.unique()):
        mask = meta.scvi_0_15_1.eq(k)
        edges = matrix[idx[mask]]
        dest = edges.indices
        coverage = meta.scvi_0_15_1.reindex(f.index).to_numpy()[dest]
        off = f.iloc[dest[np.isnan(coverage)]].value_counts()
        out.append(
            {
                "cluster": k,
                "n": mask.sum(),
                "edges": len(dest),
                "same": (coverage == k).sum(),
                "other_selected": ((coverage != k) & ~np.isnan(coverage)).sum(),
                "outside": np.isnan(coverage).sum(),
                "outside_fraction": np.isnan(coverage).mean(),
                "most_common_outside": off.index[0] if len(off) else None,
                "outside_count": off.iloc[0] if len(off) else 0,
                "first_ari": ari,
            }
        )
    return pd.DataFrame(out)


summarize(y.obsp["distances"]).to_csv(T / "neighbors.csv", index=False)
genes = [
    "P2ry12",
    "Tmem119",
    "Cx3cr1",
    "Csf1r",
    "Hexb",
    "Fcrls",
    "Tyrobp",
    "C1qa",
    "C1qb",
    "C1qc",
    "Mrc1",
    "Lyve1",
    "Pf4",
    "Cd163",
    "Lyz2",
    "Ms4a7",
    "Ccr2",
    "Ly6c2",
    "S100a8",
    "S100a9",
    "Mpo",
    "Elane",
    "Lcn2",
    "Retnlg",
    "Cxcr2",
    "Mpz",
    "Pmp22",
    "Sox10",
    "Ncmap",
    "Prx",
    "Mbp",
    "Plp1",
    "Cd3d",
    "Cd3e",
    "Trac",
    "Nkg7",
    "Gzma",
    "Cd79a",
    "Ms4a1",
    "Lgals1",
    "Dusp1",
]
x = a[idx, genes].to_df()
r = meta.scvi_0_15_1
sel = x.gt(0)
sel.groupby(r).mean().to_csv(T / "lineage_detection.csv", index_label="cluster")
sel.groupby(meta.source).mean().to_csv(T / "source_detection.csv", index_label="source")
print(
    pd.crosstab(
        r, sel[["Mpz", "Pmp22"]].all(axis=1) & sel[["P2ry12", "Fcrls"]].any(axis=1)
    )
)
scvi = pd.read_csv(HERE / "frozen6/first6/maps/scvi.csv.gz", index_col=0)
assert scvi.cluster.equals(r)
xy = pd.read_csv(HERE / "frozen6/first6/maps/first.csv.gz", index_col="uid").loc[
    f.index, ["u", "v"]
]
nn = NearestNeighbors(n_neighbors=14).fit(xy).kneighbors_graph()
summarize(nn).to_csv(T / "umap_neighbors.csv", index=False)
sel.groupby(meta.source).sum().to_csv(T / "source_counts.csv", index_label="source")
sel.groupby(r).sum().to_csv(T / "lineage_counts.csv", index_label="cluster")
