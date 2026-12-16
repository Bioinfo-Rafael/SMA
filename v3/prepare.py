"""Start with the archived QC decisions, then audit changes by capture and study."""

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from audit_inputs import read_axes, require, sample_lookup
from settings import (
    CORTEX,
    DATA,
    DESIGN,
    FULL,
    HERE,
    NUCLEI,
    RUN,
    SMA,
    STUDIES,
    TPM,
    save,
)


def recover_samples():
    old, _ = read_axes(DATA / "merged_h5ad/merged_qc_original_scale_outer.h5ad")
    extra = []
    for gse in (SMA, CORTEX):
        obs, _ = read_axes(next((DATA / "curated_h5ad").glob(gse + "_*.h5ad")))
        extra.append(obs[~obs.index.isin(old.index)])
    columns = ["source_accession", "Condition"]
    axis = pd.concat([x[columns] for x in [old, *extra]])
    axis["sample"] = sample_lookup(DATA, axis)
    axis["old"] = axis.index.isin(old.index)
    require(axis.index.is_unique, "duplicate UID")
    design = DESIGN.set_index(["source_accession", "sample"])
    meta = axis.join(design, on=["source_accession", "sample"], validate="many_to_one")
    require(meta.genotype.notna().all(), "unknown samples")
    meta["sample_id"] = meta.source_accession + "/" + meta["sample"]
    meta["capture"] = np.where(meta.gsm.eq("unassigned"), meta.sample_id, meta.gsm)
    meta["assay"] = np.where(meta.source_accession.isin(NUCLEI), "sn", "sc")
    meta["group"] = meta.model + "/" + meta.genotype + "/" + meta.treatment
    meta.loc[meta.source_accession.eq(SMA), "group"] = meta["sample"]
    meta.index.name = "uid"
    meta.to_pickle(RUN / "metadata.pkl")
    print("Matched", len(meta), "old", meta.old.sum())


def standardize_genes(a, gse):
    original = a.var.gene_symbol.astype(str)
    symbol = original.str.upper().replace({"EMR1": "ADGRE1"})
    ensembl = a.var.ensembl_id.astype(str).str.split(".").str[0]
    # Ambiguous symbols are preserved locally, never pooled as one common gene.
    collision = symbol.duplicated(keep=False) | symbol.isin(["UNKNOWN", "", "NAN"])
    name = symbol.where(
        ~collision, gse + "__" + pd.Series(np.arange(a.n_vars), index=symbol.index).astype(str)
    )
    require(name.is_unique, gse)
    a.var = pd.DataFrame(
        {"original": original.values, "ensembl": ensembl.values, "ambiguous": collision.values},
        index=pd.Index(name.values),
    )
    return {
        "gse": gse,
        "genes": a.n_vars,
        "ambiguous": int(collision.sum()),
        "ensembl": int(ensembl.str.startswith("ENSMUSG").sum()),
        "remapped": int(original.str.upper().eq("EMR1").sum()),
    }


def quality(a):
    a.X = a.X.astype("float32", copy=False)
    a.X.eliminate_zeros()
    a.var["mt"] = a.var.gene_symbol.astype(str).str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    o = a.obs
    o["mt_genes"] = a.X[:, a.var.mt.values].getnnz(axis=1)
    return o


def doublet_calls(a, gse):
    records = []
    a.obs["doublet"] = False
    a.obs["score"] = np.nan
    for capture, ids in a.obs.groupby("capture", observed=True).groups.items():
        record = {"gse": gse, "capture": capture, "n": len(ids)}
        if gse in {TPM, "GSE173524"} or len(ids) < 100:
            status = "TPM" if gse == TPM else ("HTO" if gse == "GSE173524" else "small")
            records.append(dict(**record, status=status))
            continue
        if gse == SMA:
            sub = a.obs.loc[ids]
            a.obs.loc[ids, "doublet"] = sub.predicted_doublet.eq(True)
            a.obs.loc[ids, "score"] = sub.doublet_score
            status, cutoff = "frozen6", np.nan
        else:
            sub = a[ids].copy()
            sc.pp.scrublet(
                sub,
                random_state=0,
                expected_doublet_rate=0.05,
                use_approx_neighbors=False,
                verbose=False,
            )
            require(sub.obs.doublet_score.notna().all(), capture)
            a.obs.loc[ids, "doublet"] = sub.obs.predicted_doublet.astype(bool)
            a.obs.loc[ids, "score"] = sub.obs.doublet_score
            status, cutoff = "scrublet", sub.uns["scrublet"].get("threshold", np.nan)
        called = int(a.obs.loc[ids, "doublet"].sum())
        records.append(dict(**record, status=status, cutoff=cutoff, removed=called))
        print(gse, capture, len(ids), called, cutoff)
    return pd.DataFrame(records)


def prepare_study(gse):
    meta = pd.read_pickle(RUN / "metadata.pkl")
    meta = meta[meta.source_accession.eq(gse)].copy()
    path = next((DATA / "curated_h5ad").glob(gse + "_*.h5ad"))
    a = ad.read_h5ad(RUN / "cortex.h5ad" if gse == CORTEX else path)
    total = a.n_obs
    require(a.obs_names.is_unique and meta.index.isin(a.obs_names).all(), gse)
    if gse == "GSE242939":
        o = quality(a)
        strict = o.n_genes_by_counts.between(200, 2000) & (o.pct_counts_mt < 1)
        save(
            pd.crosstab(o.index.isin(meta.index), strict, rownames=["old"], colnames=["strict"]),
            "strict242939",
        )
        meta["author_cut"] = strict.reindex(meta.index)
    a = a[meta.index].copy()
    o = quality(a)
    metrics = ["total_counts", "n_genes_by_counts", "pct_counts_mt", "mt_genes"]
    a.obs = meta.join(o[metrics], validate="one_to_one")
    o = a.obs
    if gse != TPM:
        require(
            np.isfinite(a.X.data).all()
            and (a.X.data >= 0).all()
            and np.equal(a.X.data, np.floor(a.X.data)).all(),
            gse,
        )
    if gse == SMA:
        frozen = pd.read_csv(HERE / "audit.csv.gz", index_col="uid")
        require(
            len(frozen) == len(o)
            and frozen.index.is_unique
            and np.array_equal(o.total_counts, frozen.loc[o.index, "total_counts"]),
            "SMA counts",
        )
        a.obs = o.join(frozen[["qc", "doublet_score", "predicted_doublet"]])
    elif gse == CORTEX:
        o["qc"] = (
            o.n_genes_by_counts.between(200, 7000)
            & (o.total_counts > 100)
            & (o.pct_counts_mt < 20)
            & (o.mt_genes <= 15)
        )
    else:
        o["qc"] = o.old
    qc = a.obs.copy()
    a = a[qc.qc.values].copy()
    if gse == CORTEX:
        corrected = ad.read_h5ad(path)[a.obs_names].copy()
        standardize_genes(corrected, gse)
        corrected.write_h5ad(RUN / "corrected.h5ad")
    calls = doublet_calls(a, gse)
    qc["called"] = qc.index.isin(a.obs.index[a.obs.doublet])
    qc["pass"] = qc.qc & ~qc.called
    qc["added"] = qc["pass"] & ~qc.old
    qc["lost"] = ~qc["pass"] & qc.old
    save(calls, "calls_" + gse, False)
    save(
        qc.groupby("sample_id")[["old", "qc", "called", "pass", "added", "lost"]].sum(),
        "samples_" + gse,
    )
    qc.to_csv(RUN / (gse + "_qc.csv.gz"))
    out = a[~a.obs.doublet.to_numpy()].copy()
    if gse == SMA:
        require(out.n_obs == 27397, gse)
        out.obs.drop(columns=["predicted_doublet", "doublet_score"], inplace=True)
    stat = standardize_genes(out, gse)
    stat.update(
        input=total,
        old=qc.old.sum(),
        qc=qc.qc.sum(),
        doublets=qc.called.sum(),
        final=out.n_obs,
        added=qc.added.sum(),
        lost=qc.lost.sum(),
    )
    print(stat)
    out.obs = out.obs.rename(columns={"source_accession": "gse"})
    out.write_h5ad(FULL / (gse + ".h5ad"))
    save(pd.DataFrame([stat]), "qc_" + gse, False)


def combine():
    from settings import TABLE

    for key in ("qc", "calls", "samples"):
        df = pd.concat([pd.read_csv(TABLE / f"{key}_{gse}.csv") for gse in STUDIES])
        save(df, key, False)
        print(key, len(df))
        if key == "qc":
            print(df.to_string(index=False))
            print(df.sum(numeric_only=True))
            require(df.old.sum() == 277279, "old total")


if __name__ == "__main__":
    arg = sys.argv[1]
    if arg == "metadata":
        recover_samples()
    elif arg == "summarize":
        combine()
    else:
        prepare_study(arg)
