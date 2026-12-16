"""Cluster vs all remaining candidates. Use uncorrected log expression, never latent values."""

import sys
import pandas as pd
import numpy as np
import scanpy as sc

from audit_inputs import require
from features import shared_counts, log_expression
from settings import RUN, SCOPES, SMA, save


def compare(a, labels, tag):
    """Rank expressed common genes; report effect sizes as descriptive, not replication."""
    require(a.obs_names.equals(labels.index), tag)
    groups = labels.value_counts()
    valid = groups[groups >= 2].index
    if len(valid) < 2:
        raise ValueError(f"Fewer than two groups in {tag}")
    a.obs["cluster"] = pd.Categorical(labels.astype(str))
    # In a study-restricted analysis singleton groups remain in the denominator.
    missing = groups[groups < 2]
    if len(missing):
        a.obs["cluster"] = pd.Categorical(labels.where(labels.isin(valid), -1).astype(str))
    sc.tl.rank_genes_groups(
        a,
        groupby="cluster",
        reference="rest",
        groups=valid.astype(str).tolist(),
        method="wilcoxon",
        tie_correct=True,
        n_genes=100,
        use_raw=False,
        pts=True,
    )
    result = sc.get.rank_genes_groups_df(a, group=None)
    result["rank"] = result.groupby("group", observed=True).cumcount() + 1
    result["group"] = result.group.astype(int)
    means = []
    sums = np.asarray(a.X.sum(axis=0)).ravel()
    for cl, df in result.groupby("group"):
        mask = labels.eq(cl).to_numpy()
        take = a.var_names.get_indexer(df.names)
        group_sum = np.asarray(a.X[mask].sum(axis=0)).ravel()[take]
        means.append(
            df.assign(
                n=mask.sum(),
                mean=group_sum / mask.sum(),
                mean_rest=(sums[take] - group_sum) / (len(labels) - mask.sum()),
            )
        )
    save(
        pd.concat(means).rename(columns={"group": "cluster", "names": "gene"}),
        "top100_" + tag,
        False,
    )
    print(tag, len(valid), "ranked. Fewer than two cells:", missing.index.tolist())


def run(scope):
    first = pd.read_pickle(RUN / "first.pkl")
    a = shared_counts(first.loc[first.selected & first.gse.isin(SCOPES[scope])], SCOPES[scope])
    a.X = log_expression(a.X, a.obs.total_counts)
    a = a[:, a.X.getnnz(axis=0) > 0].copy()
    within = a[a.obs.gse.eq(SMA)].copy()
    within = within[:, within.X.getnnz(axis=0) > 0].copy()
    print("common and within SMA study", a.shape, within.shape)
    for method in ["harmony", "pca"] if scope == "all11" else ["scvi", "harmony", "pca"]:
        tag = scope + "_" + method
        labels = pd.read_pickle(RUN / f"{tag}.pkl")
        compare(within, labels.loc[within.obs_names], tag + "_within")
        compare(a, labels, tag)


if __name__ == "__main__":
    run(sys.argv[1])
