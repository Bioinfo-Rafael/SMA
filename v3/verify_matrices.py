"""Check values and gene order of the two frozen 04d matrices in sparse blocks."""

import argparse
from pathlib import Path

import anndata as ad
import h5py
import pandas as pd
from audit_inputs import read_axes, require


def verify(root, out):
    data = root / "data"
    prefix = data / "merged_h5ad/merged_qc_original_scale"
    outer_path = f"{prefix}_outer.h5ad"
    inner_path = f"{prefix}_inner.h5ad"
    obs, union = read_axes(outer_path)
    other, common = read_axes(inner_path)
    require(obs.index.equals(other.index), "Unaligned merged cells")
    inner_columns = union.index.get_indexer(common.index)
    require((inner_columns >= 0).all(), "Unknown inner feature")

    rows = []
    with h5py.File(outer_path, "r") as f, h5py.File(inner_path, "r") as g:
        outer = ad.io.sparse_dataset(f["X"])
        inner = ad.io.sparse_dataset(g["X"])
        for path in sorted((data / "qc_h5ad").glob("*/*.stage1_filtered.h5ad")):
            gse = path.name.split("_")[0]
            stage, var = read_axes(path)
            symbols = pd.Index(var.gene_symbol_upper.astype(str).str.upper())
            names = ad.utils.make_index_unique(symbols)
            outer_columns = union.index.get_indexer(names)
            require((outer_columns >= 0).all(), gse)
            ids = obs.index[obs.source_accession == gse]
            start = obs.index.get_loc(ids[0])
            require(obs.index[start : start + len(ids)].equals(ids), "Unexpected v2 order")
            source_rows = stage.index.get_indexer(ids)
            require((source_rows >= 0).all(), gse)

            with h5py.File(path, "r") as h:
                source = ad.io.sparse_dataset(h["X"])
                for offset in range(0, len(ids), 2048):
                    indices = source_rows[offset : offset + 2048]
                    block = slice(start + offset, start + offset + len(indices))
                    merged = outer[block]
                    original = source[indices[0] : indices[-1] + 1][indices - indices[0]]
                    require((merged[:, outer_columns] != original).nnz == 0, f"{gse} outer")
                    require(merged.count_nonzero() == original.count_nonzero(), f"{gse} fill")
                    require((merged[:, inner_columns] != inner[block]).nnz == 0, f"{gse} inner")
            rows.append(
                {
                    "gse": gse,
                    "cells": len(ids),
                    "outer_matches_stage1": True,
                    "inner_matches_outer": True,
                    "zero_outside_source": True,
                }
            )
    require(sum(row["cells"] for row in rows) == len(obs), "Incomplete verification")
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).sort_values("gse").to_csv(out / "matrices.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v2", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    verify(args.v2, args.out)
