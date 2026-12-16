"""GPU scVI on integer counts from exactly the PCA cells and genes."""

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scvi
import torch

from audit_inputs import require
from settings import RUN, TPM, save


def train(tag, seed=0, dim=30):
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision("high")
    require(torch.cuda.is_available(), "GPU required for this run")
    x = ad.read_h5ad(RUN / f"{tag}_counts.h5ad")
    require(
        TPM not in set(x.obs.gse)
        and (x.X.data >= 0).all()
        and np.equal(x.X.data, np.floor(x.X.data)).all(),
        "scVI counts only",
    )
    source = np.load(RUN / f"{tag}_linear.npz")
    require(np.array_equal(x.obs_names, source["ids"]), "PCA inputs")
    require(x.X.sum(axis=1).min() > 0, "zero count after HVG selection")
    x.layers["counts"] = x.X
    scvi.settings.seed = seed
    scvi.model.SCVI.setup_anndata(x, layer="counts", batch_key="gse")
    model = scvi.model.SCVI(x, n_latent=dim, n_layers=1, n_hidden=128, gene_likelihood="nb")
    model.train(
        max_epochs=100,
        train_size=1.0,
        batch_size=512,
        accelerator="gpu",
        devices=1,
        plan_kwargs={"n_epochs_kl_warmup": 50},
        enable_progress_bar=False,
        enable_model_summary=False,
        enable_checkpointing=False,
        early_stopping=False,
    )
    z = model.get_latent_representation()
    loss = np.asarray(model.history["elbo_train"], dtype=float).ravel()
    require(np.isfinite(z).all() and np.isfinite(loss).all() and len(loss) == 100, "fit")
    key = f"{tag}_scvi_{seed}_{dim}"
    save(pd.DataFrame({"ELBO_loss": loss}).rename_axis("epoch"), "loss_" + key)
    np.save(RUN / f"{key}.npy", z)
    print(key, z.shape, loss[0], loss[-1])


if __name__ == "__main__":
    train(sys.argv[1], *[int(v) for v in sys.argv[2:]])
