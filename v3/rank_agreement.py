"""Rank concordance for all 45 graphs without sorting the same genes 45 times.

Apply the tie-corrected Wilcoxon statistic to each membership matrix. Each gene
has a single ranking across cells regardless of the partition. Check the base
ranks against Scanpy, which remains the source of the reported marker tables.
"""

import sys

import numpy as np
import pandas as pd
from features import log_expression, shared_counts
from scipy import sparse
from scipy.stats import rankdata
from settings import RUN, SCOPES, TABLE, save


def ranked_matrix(x):
    """Subtract the tied zero rank. Zeros then require no storage."""
    ranks = x.astype(np.float64).tocsc()
    n = ranks.shape[0]
    for j in range(ranks.shape[1]):
        values = ranks.data[ranks.indptr[j] : ranks.indptr[j + 1]]
        if len(values):
            zeros = n - len(values)
            values[:] = rankdata(values, method="average") + (zeros - 1) / 2
    center = np.asarray(ranks.mean(axis=0)).ravel()
    sumsq = np.asarray(ranks.power(2).sum(axis=0)).ravel() - n * center**2
    return ranks.tocsr(), center, np.sqrt(np.maximum(sumsq, 0) / (n * (n - 1)))


def rank_sets(tag, index, names, matrix, center, scale):
    grid = pd.read_pickle(RUN / f"{tag}_grid.pkl")
    pd.testing.assert_index_equal(grid.index, index, check_names=False)
    sets = {}
    for run, labels in grid.items():
        count = np.bincount(labels)
        membership = sparse.csr_matrix(
            (np.ones(len(labels)), (labels.to_numpy(), np.arange(len(labels))))
        )
        sums = (membership @ matrix).toarray()
        sd = np.sqrt(count * (len(labels) - count))[:, None] * scale[None, :]
        z = np.divide(sums - count[:, None] * center, sd, out=np.zeros_like(sums), where=sd > 0)
        order = np.argsort(-z, axis=1, kind="stable")[:, :100]
        for i, row in enumerate(order):
            sets[run, i] = names[row]
    base = "k15_r1.0_s0"
    results = []
    detail = pd.read_csv(TABLE / f"trials_{tag}.csv")
    for row in detail.itertuples():
        one = sets[base, row.cluster]
        two = sets[row.run, row.match]
        out = {"run": row.run, "cluster": row.cluster, "match": row.match}
        for cutoff in [15, 50, 100]:
            out[f"shared_{cutoff}"] = len(set(one[:cutoff]) & set(two[:cutoff]))
        results.append(out)
    save(pd.DataFrame(results), "agreement_" + tag, False)
    ordered = pd.DataFrame({cl: genes for (run, cl), genes in sets.items() if run == base})
    ordered.to_csv(RUN / f"recheck_{tag}.csv", index=False)
    print(tag, len(results))


def run(scope):
    first = pd.read_pickle(RUN / "first.pkl")
    use = first.selected & first.gse.isin(SCOPES[scope])
    a = shared_counts(first[use], SCOPES[scope])
    x = log_expression(a.X, a.obs.total_counts)
    keep = x.getnnz(axis=0) > 0
    mat, center, scale = ranked_matrix(x[:, keep])
    for method in ["pca", "harmony"] if scope == "all11" else ["pca", "harmony", "scvi"]:
        rank_sets(
            scope + "_" + method, a.obs_names, a.var_names.to_numpy()[keep], mat, center, scale
        )


if __name__ == "__main__":
    run(sys.argv[1])
