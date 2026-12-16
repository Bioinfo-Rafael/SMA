"""Control for effects of HVG re-ranking via PCA on the fixed common cells."""

import scanpy as sc
from first6 import graph, leiden
from fit7 import D, S, T, ad, design, meta, norm, np, pd
from sklearn.metrics import adjusted_rand_score

x = norm(ad.read_h5ad(D / "raw.h5ad"))
common = meta.index[~meta.source.isin([18, 41])]


def fit(cells, genes):
    b = x[cells, genes].copy()
    sc.pp.pca(b, n_comps=50, random_state=0, svd_solver="arpack")
    graph(b, 30, 15, 0)
    return pd.Series(leiden(b, 1, 0), index=b.obs_names)


genes = (S / "second.genes").read_text().splitlines()
base = fit(common, genes)
rows = []
for tag, drop in design.items():
    ix = meta.index[~meta.source.isin(drop)]
    names = pd.read_csv(T / f"{tag}_genes.csv").gene
    order = x.var_names[x.var_names.isin(names)]
    labels = pd.read_csv(T / f"{tag}_pca_map.csv.gz", index_col="uid").cluster
    fixed = fit(ix, genes)
    same = fit(common, order)
    if tag == "all":
        assert np.array_equal(fixed, labels)
        orig = labels
    rows.append(
        {
            "tag": tag,
            "n": len(ix),
            "hvg_shared": len(set(names) & set(genes)),
            "top30_shared": len(
                set(names[:30]) & set(pd.read_csv(T / "all_genes.csv").gene[:30])
            ),
            "all_changes_ari": adjusted_rand_score(
                orig.loc[common], labels.loc[common]
            ),
            "cells_only_ari": adjusted_rand_score(orig.loc[common], fixed.loc[common]),
            "genes_only_ari": adjusted_rand_score(base, same),
            "within_tag_ari": adjusted_rand_score(fixed, labels),
        }
    )
out = pd.DataFrame(rows)
out.to_csv(T / "pca_controls.csv", index=False)
print(out.to_string(index=False))
