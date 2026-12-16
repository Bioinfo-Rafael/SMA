"""Check cell IDs across June versions and December reports. Read labels only."""

import argparse
from pathlib import Path

import pandas as pd
from audit_inputs import read_axes, require


def microglia(root):
    path = root / "results/microglia_subclustering/adata_microglia_subclustered.h5ad"
    obs, _ = read_axes(path)
    return obs.microglia_leiden_r05.astype(str)


def export_local(root, directory):
    local = microglia(root)
    old = local.index[local == "7"]
    require(len(old) == 98, "Expected June local cluster 7")
    frozen = root / "repro/frozen6"
    old_sma_study = set((frozen / "trace98/ids.txt").read_text().splitlines())
    require(set(old[old.str.startswith("GSE208629__")]) == old_sma_study, "Old IDs")

    audit = pd.read_csv(frozen / "audit.csv.gz", index_col="uid")
    audit = audit.loc[audit.study == "GSE208629"]
    passed = audit.index[audit.qc & audit.predicted_doublet.eq(False)]
    selected = pd.read_csv(root / "repro/tables/first6/selected.csv", index_col="uid")
    cells = pd.read_csv(root / "repro/tables/eight/cells.csv.gz", index_col="uid")
    require(cells.index.equals(selected.index[~selected.source.isin([18, 41])]), "Report 8")
    require(selected.index.isin(passed).all(), "Report 6")
    refs = {
        "local06_all": local.index,
        "local06_7": old,
        "report6_qc": passed,
        "report6_selected": selected.index,
        "report8_all": cells.index,
    }
    for method, clusters in {"pca": [4, 5, 8, 11], "scvi": [1, 3, 7, 8]}.items():
        for cluster in clusters:
            refs[f"report8_{method}{cluster}"] = cells.index[cells[method] == cluster]
    for cluster in (1, 7, 8):
        refs[f"report9_pca5_scvi{cluster}"] = cells.index[
            (cells.pca == 5) & (cells.scvi == cluster)
        ]

    frames = [pd.DataFrame({"reference": name, "cell_uid": ids}) for name, ids in refs.items()]
    directory.mkdir(parents=True, exist_ok=True)
    pd.concat(frames).to_csv(directory / "reference.csv.gz", index=False)


def compare(root, directory, out):
    refs = pd.read_csv(directory / "reference.csv.gz")
    remote = microglia(root)
    final, _ = read_axes(root / "data/merged_h5ad/merged_qc_original_scale_outer.h5ad")
    source, _ = read_axes(next((root / "data/curated_h5ad").glob("GSE208629_*.h5ad")))
    destinations = {
        "curated_208629": source.index,
        "final_04d": final.index,
        "remote06_all": remote.index,
        "remote06_6": remote.index[remote == "6"],
    }
    rows = []
    for name, group in refs.groupby("reference", sort=False):
        ids = pd.Index(group.cell_uid)
        require(ids.is_unique, name)
        overlaps = {key: len(ids.intersection(index)) for key, index in destinations.items()}
        rows.append(dict(reference=name, cells=len(ids), **overlaps))
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / "history.csv", index=False)
    # Isolate the effect of the June cutoffs on the December all-cell population.
    flagged, _ = read_axes(next((root / "data/qc_h5ad").glob("*/*208629*.stage1_flagged.h5ad")))
    passed = refs.loc[refs.reference == "report6_qc", "cell_uid"]
    missing = flagged.loc[passed[~passed.isin(final.index)]]
    cols = ["Condition", "n_genes_by_counts", "total_counts", "pct_counts_mt", "qc_reason_stage1"]
    missing[cols].to_csv(out / "qc_difference.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["export", "compare"])
    parser.add_argument("--v2", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.mode == "export":
        export_local(args.v2, args.work)
    elif args.out is None:
        parser.error("--out is required for compare")
    else:
        compare(args.v2, args.work, args.out)
