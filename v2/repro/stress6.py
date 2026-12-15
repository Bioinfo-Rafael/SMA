from first6 import ad, pd, np, sc, D, norm, features, graph, leiden
import alt_train

a = ad.read_h5ad(D / "selected.h5ad")
for seed in range(3):
    for tag in ("depth", "sample"):
        if tag == "depth":
            x = a.copy()
            sc.pp.downsample_counts(x, counts_per_cell=1000, random_state=seed)
            assert (x.X.sum(1).A1 == 1000).all()
        else:
            idx = np.random.default_rng(seed).choice(
                len(a), int(len(a) * 0.8), replace=False
            )
            x = a[np.sort(idx)].copy()
        y = features(norm(x))
        if y.n_vars > 2000:
            chosen = y.var.dispersions_norm.nlargest(2000, keep="first").index
            y = y[:, y.var_names.isin(chosen)].copy()
        print(tag, seed, y.shape)
        sc.pp.pca(y, n_comps=30, random_state=seed, svd_solver="arpack")
        graph(y, 30, 15, seed)
        lab = pd.DataFrame({"pca": leiden(y, 1, seed)}, index=x.obs_names)
        alt_train.train("stress6", 0, 1, [(tag, seed, 30, x[:, y.var_names].copy())])
        with np.load(alt_train.D / "stress6" / f"{tag}_{seed}_30.npz") as z:
            assert np.array_equal(z["idx"], x.obs_names)
            y.obsm["X_pca"] = z["z"]
        graph(y, 30, 15, seed)
        lab["scvi"] = leiden(y, 1, seed)
        lab.to_csv(D / f"{tag}{seed}.csv.gz", index_label="uid")
