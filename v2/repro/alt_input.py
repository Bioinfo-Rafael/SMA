"""Rebuild counts on the server using the frozen QC decisions and feature lists."""

import importlib.metadata as md
import json

import anndata as ad
import numpy as np
import pandas as pd
from prepare import GENES, HERE, OUT, read

D = OUT / "alternatives"


def main():
    D.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(OUT / "audit.csv.gz", index_col="uid")
    pieces = []
    for r in pd.read_csv(HERE / "samples.csv", dtype=str).itertuples():
        a, _ = read(r)
        o = meta.loc[a.obs_names]
        assert np.array_equal(o.total_counts, a.X.sum(1).A1)
        a = a[o.singlet.values].copy()
        a.obs = o[o.singlet].copy()
        pieces.append(a)
    assert all(a.var_names.equals(pieces[0].var_names) for a in pieces)
    x = ad.concat(pieces)
    assert x.obs_names.is_unique
    x.obs["predicted_doublet"] = x.obs.predicted_doublet.astype(bool)
    x.obs.index.name = None
    x.write_h5ad(D / "all.h5ad")
    features = pd.read_csv(OUT / "GSE208629/features.csv.gz")
    for name, tag, size in [
        ("core", "reference_000", 3232),
        ("broad", "inclusive_095", 4559),
    ]:
        genes = features[features.run == tag].gene.tolist()
        mask = (x.obs.study == "GSE208629") & (
            x.obs.core if name == "core" else x.obs.singlet
        )
        assert len(genes) == len(set(genes)) == 2000 and set(genes).isdisjoint(GENES)
        y = x[mask, genes].copy()
        print(name, y.shape, y.X.sum(1).min(), flush=True)
        assert y.n_obs == size and y.X.sum(1).min() > 0
        y.obs = pd.DataFrame(index=y.obs_names)
        y.write_h5ad(D / f"{name}.h5ad")
        (D / f"{name}.genes").write_text("\n".join(genes) + "\n")
    (D / "versions.json").write_text(
        json.dumps(
            {
                n: md.version(n)
                for n in [
                    "cnmf",
                    "scvi-tools",
                    "torch",
                    "anndata",
                    "numpy",
                    "pandas",
                    "scipy",
                    "scanpy",
                    "scikit-learn",
                    "igraph",
                    "leidenalg",
                    "harmonypy",
                ]
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
