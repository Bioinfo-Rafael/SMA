"""Rebuild myeloid candidates from individual count matrices. No old labels are inputs."""

from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy.io import mmread
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[0]
OUT = BASE / "results/repro"
CFG = json.loads((HERE / "config.json").read_text())
PANELS = CFG["panels"]
GENES = sorted(set(sum(PANELS.values(), [])))


def read(r):
    d = BASE / "data/extracted" / r.study
    if r.study == "GSE208629":
        prefix = f"{r.gsm}_{r.tag}_"
        paths = [
            d / (prefix + name + ".gz")
            for name in ("matrix.mtx", "features.tsv", "barcodes.tsv")
        ]
        x = mmread(paths[0]).T.tocsr().astype("float32")
        feat = pd.read_csv(paths[1], sep="\t", header=None)
        bc = pd.read_csv(paths[2], header=None)[0]
        a = ad.AnnData(
            x,
            obs=pd.DataFrame(index=bc.to_numpy()),
            var=pd.DataFrame(index=feat[1].to_numpy()),
        )
        tag = r.tag
    else:
        paths = [d / f"{r.gsm}_SOD1_s{r.tag}_filtered_feature_bc_matrix.h5"]
        a = sc.read_10x_h5(paths[0])
        tag = "SOD1-s" + r.tag
    assert a.obs_names.is_unique and (a.X.data >= 0).all() and (a.X.data % 1 == 0).all()
    a.obs_names = f"{r.study}__{r.study}_{tag}_" + a.obs_names
    assert all((a.var_names == g).sum() == 1 for g in GENES)
    a.var_names_make_unique()
    for key in ["study", "gsm", "group"]:
        a.obs[key] = getattr(r, key)
    return a, paths


def hits(a, panel):
    return np.asarray((a[:, PANELS[panel]].X > 0).sum(axis=1)).ravel()


def prepare(r):
    a, paths = read(r)
    a.var["mt"] = a.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(
        a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    o = a.obs
    o["qc"] = (
        (o.n_genes_by_counts >= CFG["min_genes"])
        & (o.total_counts >= CFG["min_umi"])
        & (o.pct_counts_mt <= CFG["max_mt_pct"])
    )
    b = a[o.qc].copy()
    sc.pp.scrublet(
        b,
        random_state=0,
        expected_doublet_rate=0.05,
        use_approx_neighbors=False,
        verbose=False,
    )
    assert b.obs.doublet_score.notna().all() and b.obs.predicted_doublet.notna().all()
    o[["doublet_score", "predicted_doublet"]] = b.obs[
        ["doublet_score", "predicted_doublet"]
    ]
    o["myeloid_hits"] = hits(a, "myeloid")
    o["resident_hits"] = hits(a, "resident")
    o["bam_hits"] = hits(a, "BAM")
    o["broad"] = o.qc & (o.myeloid_hits >= CFG["myeloid_min"])
    o["singlet"] = o.broad & o.predicted_doublet.eq(False)
    o["core"] = (
        o.singlet
        & (o.resident_hits >= CFG["resident_min"])
        & (o.bam_hits < CFG["bam_min"])
    )
    print(
        r.gsm,
        len(o),
        o[["qc", "broad", "singlet", "core"]].sum().to_dict(),
        "doublet rate",
        b.obs.predicted_doublet.mean(),
        flush=True,
    )
    return a[o.broad].copy(), o.copy(), paths


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    samples = pd.read_csv(HERE / "samples.csv", dtype=str)
    assert samples.gsm.is_unique
    paths = [HERE / "samples.csv", HERE / "config.json"]
    pieces = []
    audit = []
    for row in samples.itertuples():
        a, o, p = prepare(row)
        pieces.append(a)
        audit.append(o)
        paths.extend(p)
    assert all(a.var_names.equals(pieces[0].var_names) for a in pieces)
    obs = pd.concat(audit, verify_integrity=True)
    obs.to_csv(OUT / "audit.csv.gz", index_label="uid")
    a = ad.concat(pieces, merge="same")
    a.obs["predicted_doublet"] = a.obs.predicted_doublet.astype(bool)
    a.write_h5ad(OUT / "counts.h5ad")
    with (OUT / "inputs.sha256").open("w") as f:
        for path in paths:
            with path.open("rb") as fp:
                print(
                    hashlib.file_digest(fp, "sha256").hexdigest(),
                    path.relative_to(BASE.parent),
                    sep="  ",
                    file=f,
                )


if __name__ == "__main__":
    with threadpool_limits(1):
        main()
