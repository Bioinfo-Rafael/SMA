"""Encode the frozen counts on CPU workers or one GPU. Store every fit for restartable graph tests."""

import gc
import os
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scvi
import torch
from alt_input import D


def design(scope):
    data = ad.read_h5ad(D / "all.h5ad")
    mask = (data.obs.study == "GSE208629") & (
        data.obs.core if scope == "core" else data.obs.singlet
    )
    base = data[mask].copy()
    names = (D / f"{scope}.genes").read_text().splitlines()
    all_i = np.arange(base.n_obs)

    def project(idx, depth=None):
        sub = ad.AnnData(
            base.X[idx].copy(),
            obs=pd.DataFrame(index=base.obs_names[idx]),
            var=pd.DataFrame(index=base.var_names),
        )
        if depth is not None:
            sc.pp.downsample_counts(sub, counts_per_cell=1000, random_state=depth)
            assert (sub.X.sum(axis=1).A1 == 1000).all()
        return sub[:, names].copy()

    yield "reference", 0, 30, project(all_i)
    for dim in (20, 50):
        yield "dim", 0, dim, project(all_i)
    for seed in range(10):
        rng = np.random.default_rng(seed)
        sub = np.sort(rng.choice(all_i, size=int(0.8 * len(all_i)), replace=False))
        groups = [
            np.flatnonzero(base.obs.gsm.values == g)
            for g in sorted(base.obs.gsm.unique())
        ]
        bal = np.sort(
            np.concatenate(
                [rng.choice(i, min(map(len, groups)), replace=False) for i in groups]
            )
        )
        yield "subsample", seed, 30, project(sub)
        yield "balanced", seed, 30, project(bal)
        yield "depth", seed, 30, project(all_i, seed)
        if seed > 0:
            yield "retrain", seed, 30, project(all_i)


def train(scope, i, n, inputs=None):
    accelerator = os.environ.get("SMA_ACCELERATOR", "cpu")
    if accelerator not in ("cpu", "gpu"):
        raise ValueError("SMA_ACCELERATOR must be cpu or gpu")
    if accelerator == "gpu" and not torch.cuda.is_available():
        raise RuntimeError(
            "CUDA unavailable. Use .venv-gpu/bin/python and check GPU visibility."
        )
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision("high")
    out = D / scope
    out.mkdir(exist_ok=True)
    for j, (tag, seed, dim, x) in enumerate(
        design(scope) if inputs is None else inputs
    ):
        if j % n != i:
            continue
        f = out / f"{tag}_{seed}_{dim}.npz"
        if f.exists():
            with np.load(f) as saved:
                if str(saved.get("accelerator", "cpu")) != accelerator:
                    raise RuntimeError(
                        f"Conflicting cached fit {f}. Use a fresh workspace."
                    )
            continue
        t = time.time()
        assert x.X.min() >= 0 and x.X.sum(1).min() > 0 and x.n_vars == 2000
        scvi.settings.seed = seed
        scvi.model.SCVI.setup_anndata(x)
        model = scvi.model.SCVI(
            x, n_latent=dim, n_layers=1, n_hidden=128, gene_likelihood="nb"
        )
        model.train(
            max_epochs=100,
            train_size=1.0,
            batch_size=512,
            accelerator=accelerator,
            devices=1,
            plan_kwargs={"n_epochs_kl_warmup": 50},
            enable_progress_bar=False,
            enable_model_summary=False,
            enable_checkpointing=False,
            early_stopping=False,
        )
        z = model.get_latent_representation()
        assert np.isfinite(z).all()
        loss = np.asarray(model.history["elbo_train"], dtype=float).ravel()
        assert np.isfinite(loss).all() and len(loss) == 100
        np.savez_compressed(
            f,
            idx=np.asarray(x.obs_names, dtype=str),
            z=z,
            elbo=loss,
            accelerator=accelerator,
        )
        print(
            "FIT",
            scope,
            f.stem,
            z.shape,
            round(time.time() - t, 1),
            loss[0],
            loss[-1],
            flush=True,
        )
        del model, x
        gc.collect()


if __name__ == "__main__":
    train(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
