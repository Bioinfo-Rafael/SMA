"""Materialize only author-matched GSE206330 counts, in v2 row order."""

import gzip
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from audit_inputs import read_axes, require


def convert(data: Path, out: Path):
    obs, _ = read_axes(next((data / "curated_h5ad").glob("GSE206330_*.h5ad")))
    wanted = obs.index.str.removeprefix("GSE206330__GSE206330_")
    path = data / "raw/GSE206330/GSE206330_preprocessed_data.txt.gz"
    genes, blocks = [], []
    with gzip.open(path, "rt") as stream:
        header = pd.Index(stream.readline().replace('"', "").replace(".", "-").split())
        take = header.get_indexer(wanted)
        require(wanted.is_unique and (take >= 0).all(), "Cortex IDs")
        block = np.empty((512, len(wanted)), dtype=np.float32)
        for i, line in enumerate(stream):
            gene, row = line.split(" ", 1)
            values = np.fromstring(row, dtype=np.float32, sep=" ")
            require(values.size == len(header), gene)
            genes.append(gene.strip('"'))
            block[i % len(block)] = values[take]
            if (i + 1) % len(block) == 0:
                blocks.append(sparse.csr_matrix(block))
            if (i + 1) % 10000 == 0:
                print(i + 1, "genes")
        if len(genes) % len(block):
            blocks.append(sparse.csr_matrix(block[: len(genes) % len(block)]))
    require(len(set(genes)) == len(genes) == 46983, "Cortex gene axis")
    var = pd.DataFrame({"gene_symbol": genes, "ensembl_id": "unknown"}, index=genes)
    counts = ad.AnnData(sparse.vstack(blocks).T.tocsr(), obs=obs, var=var)
    print("Unnormalized cortex", counts.shape)
    counts.write_h5ad(out)


if __name__ == "__main__":
    from settings import DATA, RUN

    convert(DATA, RUN / "cortex.h5ad")
