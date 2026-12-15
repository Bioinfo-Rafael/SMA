from first6 import (
    ad,
    pd,
    np,
    sc,
    D,
    T,
    state,
    norm,
    features,
    graph,
    leiden,
    scores,
    make_groups,
    PANELS,
)
import alt_train


def main():
    a = ad.read_h5ad(D / "selected.h5ad")
    print(a.shape)
    b = norm(a)
    y = features(b)
    assert y.n_vars == 2000
    (T / "second.genes").write_text("\n".join(y.var_names) + "\n")
    marker = b[:, sum(state.values(), []) + PANELS["cycle"]].to_df()
    pd.concat([scores(b, state), marker], axis=1).to_csv(
        D / "state.csv.gz", index_label="uid"
    )
    lab = {}
    for method in ("pca", "scvi"):
        for seed in range(5):
            if method == "pca":
                if seed == 0:
                    sc.pp.pca(y, n_comps=50, random_state=0, svd_solver="arpack")
                    coords = y.obsm["X_pca"][:, :30].copy()
            else:
                x = a[:, y.var_names].copy()
                alt_train.train("second6", 0, 1, [("ref", seed, 30, x)])
                with np.load(alt_train.D / "second6" / f"ref_{seed}_30.npz") as z:
                    assert np.array_equal(z["idx"], a.obs_names)
                    coords = z["z"]
            c = ad.AnnData(obs=pd.DataFrame(index=a.obs_names))
            c.obsm["X_pca"] = coords
            for k in [15, 10, 20] if seed == 0 else [15]:
                graph(c, 30, k, 0)
                for r in [1, 0.7, 1.3] if seed == 0 else [1]:
                    key = f"{method}_{seed}_{k}_{r}"
                    lab[key] = leiden(c, r, seed)
                    if k == 15 and seed == 0 and r == 1:
                        sc.tl.rank_genes_groups(
                            make_groups(b, lab[key]),
                            "cluster",
                            method="t-test",
                            n_genes=20,
                            use_raw=False,
                        )
                        sc.get.rank_genes_groups_df(b, group=None).to_csv(
                            T / f"{method}_deg.csv", index=False
                        )
            pd.DataFrame(lab, index=a.obs_names).to_csv(
                D / "second_labels.csv.gz", index_label="uid"
            )
            print(method, seed)


if __name__ == "__main__":
    main()
