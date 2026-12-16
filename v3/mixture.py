"""Post hoc sensitivities for a myelin-rich and a single-study monocyte-like cluster."""

import pandas as pd
import scanpy as sc

from embed import harmony
from features import shared_counts, select_hvg
from settings import RUN, SCOPES, save
from sensitivity import evaluate


def main():
    first = pd.read_pickle(RUN / "first.pkl")
    rows = []
    for scope in ["count9", "all11"]:
        studies = SCOPES[scope]
        base = first.loc[first.selected & first.gse.isin(studies)]
        a = shared_counts(base, studies)
        ref = pd.read_pickle(RUN / f"{scope}_harmony.pkl")
        for omit in [[75], [22], [22, 75]]:
            if 22 in omit and scope == "count9":
                continue
            subset = a[~a.obs.cluster.isin(omit)].copy()
            key = scope + "_omit_" + "_".join(map(str, omit))
            y = select_hvg(subset, key)
            sc.pp.pca(y, n_comps=50, random_state=0, svd_solver="arpack")
            z = harmony(y.obsm["X_pca"][:, :30], y.obs)
            rows.append(evaluate(z, y.obs_names, key, scope + "_harmony", ref, first.group))
    save(pd.concat(rows), "sensitivity_mix", False)


if __name__ == "__main__":
    main()
