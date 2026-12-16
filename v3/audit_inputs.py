"""Audit saved v2 matrices, sample metadata and feature availability. Never fit a model."""

import argparse
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from check_counts import check_cortex_counts

HERE = Path(__file__).resolve().parent
COUNT_STATE = "raw_count_like"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_axes(path):
    """Read only the two annotated axes of a sparse AnnData file."""
    with h5py.File(path, "r") as f:
        obs = ad.io.read_elem(f["obs"])
        var = ad.io.read_elem(f["var"])
        require(tuple(f["X"].attrs["shape"]) == (len(obs), len(var)), path)
        require(obs.index.is_unique and var.index.is_unique, path)
        require(obs.index.equals(pd.Index(obs["cell_uid"])), path)
        return obs, var


def read_merged(data):
    prefix = data / "merged_h5ad/merged_qc_original_scale"
    outer, union = read_axes(f"{prefix}_outer.h5ad")
    inner, common = read_axes(f"{prefix}_inner.h5ad")
    columns = ["source_accession", "Condition", "qc_preprocessing_state", "qc_pass_final"]
    pd.testing.assert_frame_equal(outer[columns], inner[columns])
    require(outer.qc_pass_final.all(), "Failed QC in final 04d")
    flagged, _ = read_axes(f"{prefix}_outer.flagged.h5ad")
    require(flagged.index[flagged.qc_pass_final].equals(outer.index), "04d cell order")
    return outer, union.index, common.index, flagged


def inspect_scale(path):
    """Check every stored entry of the CSR matrix, including cells removed by 04d."""
    fractional = 0
    with h5py.File(path, "r") as f:
        values = f["X/data"]
        step = 4_000_000
        for start in range(0, len(values), step):
            block = values[start : start + step]
            require(np.isfinite(block).all() and block.min() >= 0, path)
            fractional += np.count_nonzero(block != np.floor(block))
    return fractional


def inspect_datasets(root, final, flagged, union, common):
    data = root / "data"
    old = pd.read_csv(root / "results/preprocessing_state/preprocessing_state_summary.csv")
    summary, genes_before, genes_after = [], {}, {}
    for row in old.sort_values("source_accession").itertuples():
        gse, state = row.source_accession, row.guess_preprocessing
        with h5py.File(data / "curated_h5ad" / f"{row.dataset_id}.h5ad", "r") as f:
            require(tuple(f["X"].attrs["shape"]) == (row.n_cells, row.n_genes), gse)
            before = ad.io.read_elem(f["var"])
        original = pd.Index(before.gene_symbol_upper.astype(str).str.upper())
        genes_before[gse] = set(ad.utils.make_index_unique(original))
        path = data / "qc_h5ad" / state / f"{row.dataset_id}.stage1_filtered.h5ad"
        obs, var = read_axes(path)
        subset = flagged.loc[flagged.source_accession == gse]
        require(obs.index.equals(subset.index), f"04d input mismatch: {gse}")
        require((subset.qc_preprocessing_state == state).all(), gse)
        require((obs.Condition.to_numpy() == subset.Condition.to_numpy()).all(), gse)
        symbols = pd.Index(var.gene_symbol_upper.astype(str).str.upper())
        # Match the exact v2 04d join, retaining the collision count for review.
        genes_after[gse] = set(ad.utils.make_index_unique(symbols))
        fractional = inspect_scale(path)
        if state == COUNT_STATE:
            require(fractional == 0, f"Noninteger count in {gse}")
        n = int(subset.qc_pass_final.sum())
        summary.append(
            {
                "gse": gse,
                "state": state,
                "input_rows": row.n_cells,
                "input_genes": row.n_genes,
                "excluded_stage1": row.n_cells - len(obs),
                "stage1_cells": len(obs),
                "stage1_genes": len(var),
                "duplicate_symbols": int(symbols.duplicated().sum()),
                "mt_genes": int(var.mt.sum()),
                "fractional_entries": fractional,
                "excluded_04d": len(obs) - n,
                "final_cells": n,
                "median_input_sum": round(row.row_sum_median, 4),
            }
        )
    require(set.union(*genes_after.values()) == set(union), "outer genes")
    require(set.intersection(*genes_after.values()) == set(common), "inner genes")
    table = pd.DataFrame(summary).set_index("gse")
    require(table.final_cells.sum() == len(final), "04d total")
    return table, genes_before, genes_after


def marker_coverage(before, after, common):
    rows = []
    for panel in pd.read_csv(HERE / "markers.csv").itertuples():
        for gene in panel.genes.split():
            key = gene.upper()
            status = {}
            for gse, symbols in after.items():
                if key in symbols:
                    status[gse] = "present"
                elif key in before[gse]:
                    status[gse] = "filtered"
                else:
                    status[gse] = "absent"
            rows.append(
                dict(
                    stage=panel.stage, panel=panel.panel, gene=gene, inner=key in common, **status
                )
            )
    return pd.DataFrame(rows)


def feature_sets(before, after, raw):
    """Compare intersections with and without the per-study min_cells filter."""
    requested = {
        g.upper() for line in pd.read_csv(HERE / "markers.csv").genes for g in line.split()
    }
    rows = []
    for tag, studies in [("all", sorted(before)), ("raw_count_like", list(raw))]:
        for stage, genes in [("curated", before), ("stage1", after)]:
            sets = [genes[gse] for gse in studies]
            common = set.intersection(*sets)
            rows.append(
                {
                    "scope": tag,
                    "stage": stage,
                    "datasets": len(studies),
                    "union": len(set.union(*sets)),
                    "intersection": len(common),
                    "requested_in_intersection": len(requested & common),
                    "missing_markers": " ".join(sorted(requested - common)),
                }
            )
    return pd.DataFrame(rows)


def sample_lookup(data, final):
    """Read only required sidecar columns. Keep the original v2 labels for comparison."""
    cols = ["cell_uid", "sample_label", "gsm_id", "meta_SampleID", "meta_orig.ident"]
    chunks = pd.read_csv(
        data / "curated_h5ad/original_obs_metadata_by_cell.csv",
        chunksize=100_000,
        usecols=cols,
        dtype=str,
    )
    meta = pd.concat(c[c.cell_uid.isin(final.index)] for c in chunks).set_index("cell_uid")
    require(meta.index.is_unique and len(meta) == len(final), "sidecar ID mismatch")
    df = final[["source_accession", "Condition"]].join(meta, validate="one_to_one")
    df["sample"] = df.sample_label
    for gse, column in {
        "GSE167198": "gsm_id",
        "GSE173524": "meta_SampleID",
        "GSE295514": "meta_orig.ident",
    }.items():
        mask = df.source_accession == gse
        df.loc[mask, "sample"] = df.loc[mask, column]

    # Non-demultiplexed GSM5101954 includes a sample index before the colon.
    key = pd.read_csv(
        data / "raw/GSE167327/GSE167327.txt.gz", sep="\t", skiprows=2, header=None, usecols=[0, 6]
    )
    lookup = key.set_index(key[6].str.strip("*"))[0]
    mask = df.source_accession == "GSE167327"
    codes = df.index[mask].str.extract(r"-([ACGT]{8}):", expand=False)
    df.loc[mask, "sample"] = codes.map(lookup)
    require(df["sample"].notna().all() and not df["sample"].eq("unknown").any(), "sample ID")
    return df["sample"]


def sample_counts(data, final):
    df = final[["source_accession", "Condition"]].copy()
    df["sample"] = sample_lookup(data, final)
    return (
        df.groupby(["source_accession", "sample", "Condition"], observed=True, sort=True)
        .size()
        .reset_index(name="cells")
    )


def main(root, out):
    data = root / "data"
    final, union, common, flagged = read_merged(data)
    table, before, after = inspect_datasets(root, final, flagged, union, common)
    samples = sample_counts(data, final)
    cortex = final.index[final.source_accession == "GSE206330"]
    count_check = check_cortex_counts(data, cortex.str.removeprefix("GSE206330__GSE206330_"))
    raw = table.index[table.state == COUNT_STATE]
    out.mkdir(parents=True, exist_ok=True)
    feature_sets(before, after, raw).to_csv(out / "feature_sets.csv", index=False)
    table.to_csv(out / "qc.csv")
    samples.to_csv(out / "samples.csv", index=False)
    marker_coverage(before, after, common).to_csv(out / "markers.csv", index=False)
    pd.DataFrame([count_check]).to_csv(out / "cortex.csv", index=False)
    print("04d exclusions", flagged.qc_reason_integrated.value_counts().to_dict())
    print("GSE206330", count_check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v2", type=Path, required=True, help="Existing v2 directory")
    parser.add_argument("--out", type=Path, required=True, help="Directory for audit tables")
    args = parser.parse_args()
    main(args.v2, args.out)
