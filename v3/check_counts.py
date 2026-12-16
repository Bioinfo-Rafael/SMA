"""Inspect the unused, unnormalized GSE206330 table without loading a dense matrix."""

import gzip
from pathlib import Path

import pandas as pd


def check_cortex_counts(data: Path, retained: pd.Index) -> dict:
    directory = data / "raw/GSE206330"
    metadata = pd.read_csv(
        directory / "GSE206330_processed_SoupX_corrected_metadata.csv.gz", index_col=0
    )
    genes = []
    with gzip.open(directory / "GSE206330_preprocessed_data.txt.gz", "rb") as stream:
        # Header uses a dot where the metadata uses a hyphen before the pool ID.
        ids = pd.Index(stream.readline().decode().replace('"', "").split())
        ids = ids.str.replace(".", "-", regex=False)
        if not ids.is_unique or not metadata.index.is_unique:
            raise ValueError("GSE206330 duplicate IDs after harmonization")
        for line_number, row in enumerate(stream, 2):
            gene, values = row.rstrip().split(b" ", 1)
            genes.append(gene.strip(b'"').decode())
            if len(values.split()) != len(ids) or values.translate(None, b"0123456789 "):
                raise ValueError(f"Invalid count or width in GSE206330 line {line_number}")

    if len(metadata.index.difference(ids)) or len(retained.difference(metadata.index)):
        raise ValueError("GSE206330 unmatched cells")
    return {
        "columns": len(ids),
        "gene_rows": len(genes),
        "distinct_symbols": len(set(genes)),
        "integer_nonnegative": True,
        "matched_metadata": len(metadata),
        "matched_final": len(retained),
        "columns_outside_metadata": len(ids.difference(metadata.index)),
    }
