"""Quantify the requested gene panel on fixed report 8 and legacy partitions."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
T = H / "tables/eight"
O = T / "dam"
O.mkdir(exist_ok=True)
genes = [
    "Apoe",
    "Tyrobp",
    "Trem2",
    "Gpnmb",
    "Cst7",
    "Lpl",
    "C1qa",
    "C1qb",
    "C1qc",
    "P2ry12",
    "Tmem119",
    "Cx3cr1",
    "Sall1",
]
extra = [
    "Mrc1",
    "Lyve1",
    "Pf4",
    "Ms4a7",
    "Fcrls",
    "Gpr34",
    "Siglech",
    "Olfml3",
    "Csf1r",
    "Aif1",
    "Hexb",
]
allgenes = genes + extra


def extract():
    import h5py

    with h5py.File(
        H.parent / "results/microglia_subclustering/adata_microglia_subclustered.h5ad"
    ) as f:

        def obs(name):
            col = f["obs"][name]
            if isinstance(col, h5py.Group):
                return pd.Categorical.from_codes(
                    col["codes"][:], col["categories"].asstr()[:]
                )
            return col.asstr()[:]

        m = pd.DataFrame(
            {
                "uid": obs("cell_uid"),
                "study": obs("source_accession"),
                "old": obs("microglia_leiden_r05"),
            }
        ).set_index("uid")
    assert m.index.is_unique and len(m) == 66850 and m.old.eq("7").sum() == 98
    ix = m.index.str.startswith("GSE208629__") | m.index.str.startswith(
        tuple(f"GSE287569__GSE287569_SOD1-s{i}_" for i in [1, 2, 3, 4, 7, 8, 9, 10])
    )
    m.loc[ix, ["old"]].to_csv(O / "legacy_labels.csv.gz")


def counts():
    from prepare import read

    target = pd.read_csv(T / "cells.csv.gz", index_col="uid")[
        ["pca", "scvi", "group", "total_counts"]
    ]
    june = pd.read_csv(O / "legacy_labels.csv.gz", index_col="uid")
    ids = target.index.union(june.index)
    out = []
    for r in pd.read_csv(H / "samples.csv", dtype=str).itertuples():
        a, _ = read(r)
        x = a[a.obs_names.isin(ids)]
        assert set(allgenes) <= set(x.var_names)
        d = x[:, allgenes].to_df().astype(int)
        d["total_counts"] = x.X.sum(1).A1.astype(int)
        d["gsm"] = r.gsm
        d["group"] = r.group
        d["study"] = r.study
        out.append(d)
    df = pd.concat(out).loc[ids].join(june).join(target[["pca", "scvi"]])
    assert len(df) == len(ids) and df.index.is_unique and (df.total_counts > 0).all()
    assert np.array_equal(df.loc[target.index, "total_counts"], target.total_counts)
    assert df.loc[target.index, "group"].equals(target.group)
    for c in ["old", "pca", "scvi"]:
        df[c] = df[c].astype("Int64")
    df.to_csv(O / "counts.csv.gz", index_label="uid")


def normalise(m):
    return np.log1p(m[allgenes].div(m.total_counts, axis=0) * 10000)


def qualify(y, ref, q):
    a, b = ref[["Apoe", "Tyrobp"]].quantile(1 - q)
    c = ref.Trem2.quantile(q)
    hit = (y.Apoe >= a) & (y.Tyrobp >= b) & (y.Trem2 <= c)
    return hit, (a, b, c)


def summarize():
    df = pd.read_csv(O / "counts.csv.gz", index_col="uid")
    sets = {
        "current": df[df.scvi.notna()].copy(),
        "june": df[df.old.notna() & df.study.eq("GSE208629")].copy(),
        "als": df[df.study.eq("GSE287569")].copy(),
    }
    assert (
        len(sets["current"]) == 4087
        and len(sets["june"]) == 3006
        and len(sets["als"]) == 3542
    )
    old = sets["june"]
    assert set(old.index[old.old.eq(7)]) == set(
        (H / "frozen6/trace98/ids.txt").read_text().splitlines()
    )
    rows = []
    values = []
    cuts = []
    by_umi = []
    individual = []
    for tag, m in sets.items():
        y = normalise(m)
        cells = pd.DataFrame(index=m.index)
        for q, key in [
            (0.25, "strict"),
            (0.3333333333333333, "third"),
            (0.5, "median"),
        ]:
            hit, (a, b, c) = qualify(y, y, q)
            cells[key] = hit
            cuts.append(
                {
                    "set": tag,
                    "rule": key,
                    "Apoe_min": a,
                    "Tyrobp_min": b,
                    "Trem2_max": c,
                }
            )
        aa, bb = y[["Apoe", "Tyrobp"]].quantile(0.75)
        cutoff = 1e4 / np.expm1(y.Trem2.quantile(0.25))
        cells["one_umi_above"] = m.total_counts < cutoff
        cells["strict_one_above"] = cells.strict & cells.one_umi_above
        cells["high_both"] = (y.Apoe >= aa) & (y.Tyrobp >= bb)
        cells["triple_nonzero"] = cells.strict & y.Trem2.gt(0)
        cells["triple_zero"] = cells.strict & y.Trem2.eq(0)
        cells["bam3"] = m[["Mrc1", "Lyve1", "Pf4"]].gt(0).all(axis=1)
        cells["resident"] = m[
            ["P2ry12", "Tmem119", "Fcrls", "Siglech", "Gpr34", "Olfml3"]
        ].gt(0).sum(1).ge(2) & m[["Csf1r", "Aif1", "Hexb", "C1qa", "C1qb", "C1qc"]].gt(
            0
        ).sum(1).ge(2)
        cells["strict_resident"] = cells.strict & cells.resident
        cells["strict_bam3"] = cells.strict & cells.bam3
        cells["Trem2zero"] = y.Trem2.eq(0)
        cells["gcl"] = m[["Gpnmb", "Cst7", "Lpl"]].gt(0).sum(1).ge(2)
        cells["strict_gcl"] = cells.strict & cells.gcl
        cells["home2"] = m[["P2ry12", "Tmem119", "Cx3cr1", "Sall1"]].gt(0).sum(1).ge(2)
        cells["strict_home2"] = cells.strict & cells.home2
        cells["group_cut"] = False
        cells["depth_cut"] = False
        bins = pd.cut(
            m.total_counts,
            [0, 1500, 2000, 3000, 5000, 8000, 12000, np.inf],
            right=False,
        )
        for group, idx in m.groupby("group").groups.items():
            cells.loc[idx, "group_cut"] = qualify(y.loc[idx], y.loc[idx], 0.25)[0]
        for interval, idx in m.groupby(bins, observed=True).groups.items():
            yy = y.loc[idx]
            cells.loc[idx, "depth_cut"] = qualify(yy, yy, 0.25)[0]
            for group, sub in m.loc[idx].groupby("group"):
                by_umi.append(
                    {
                        "set": tag,
                        "interval": str(interval),
                        "group": group,
                        "n": len(sub),
                        "strict": cells.loc[sub.index, "strict"].sum(),
                        "depth_cut": cells.loc[sub.index, "depth_cut"].sum(),
                    }
                )
        individual.append(cells.assign(dataset=tag))
        comparisons = [("overall", "all", m.index)]
        for method in ["scvi", "pca"] if tag == "current" else ["old"]:
            comparisons.extend(
                (method, str(int(k)), ix) for k, ix in m.groupby(method).groups.items()
            )
        for name, flag in [
            ("high_both", cells.high_both),
            ("rest", ~cells.high_both),
            ("other_scvi1", m.scvi.ne(1) & m.scvi.notna()),
            ("strict", cells.strict),
        ]:
            if flag.any():
                comparisons.append(("subset", name, m.index[flag]))
        if tag == "june":
            comparisons.append(("old", "other", m.index[m.old.ne(7)]))
        if tag == "als":
            comparisons.extend(
                ("sample", k, ix) for k, ix in m.groupby("gsm").groups.items()
            )
        for method, cluster, ix in comparisons:
            parts = [("all", m.loc[ix])]
            if method in {"overall", "sample"} or (
                method == "subset" and cluster in {"high_both", "rest"}
            ):
                parts.extend(m.loc[ix].groupby("group"))
            for group, sub in parts:
                if method == "sample" and group == "all":
                    continue
                flags = cells.loc[sub.index]
                header = {
                    "set": tag,
                    "method": method,
                    "cluster": cluster,
                    "group": group,
                    "n": len(sub),
                }
                rows.append(
                    {
                        **header,
                        "umi_median": sub.total_counts.median(),
                        **flags.sum().to_dict(),
                        "strict_pct": flags.strict.mean() * 100,
                        "depth_pct": flags.depth_cut.mean() * 100,
                        "resident_pct": flags.strict_resident.sum()
                        / flags.resident.sum()
                        * 100
                        if flags.resident.sum()
                        else np.nan,
                    }
                )
                yy = y.loc[sub.index]
                ref = y if group == "all" else y[m.group == group]
                rest = ref.drop(sub.index)
                cp = sub[allgenes].div(sub.total_counts, axis=0).mean() * 1e4
                avg = yy.mean()
                diff = avg - rest.mean()
                for g in allgenes:
                    values.append(
                        {
                            **header,
                            "gene": g,
                            "mean": avg[g],
                            "mean_CP10k": cp[g],
                            "detected": (yy[g] > 0).sum(),
                            "pct": (yy[g] > 0).mean() * 100,
                            "rest_delta": diff[g],
                        }
                    )
    for data, name in [
        (rows, "joint"),
        (values, "genes"),
        (by_umi, "depth"),
        (cuts, "thresholds"),
    ]:
        pd.DataFrame(data).to_csv(O / f"{name}.csv", index=False, float_format="%.8g")
    pd.concat(individual).to_csv(O / "flags.csv.gz", index_label="uid")
    result = pd.DataFrame(values)
    groups = (
        result.query("method=='sample'")
        .groupby(["group", "gene"])["mean"]
        .mean()
        .unstack()
    )
    summaries = []
    for tag in ["current", "june"]:
        xv = result[(result["set"] == tag) & (result.method == "overall")].set_index(
            ["group", "gene"]
        )
        for gene in genes:
            row = {"set": tag, "gene": gene}
            for group in ["SMA", "Con"]:
                entry = xv.loc[(group, gene)]
                row[group + "_mean"] = entry["mean"]
                row[group + "_pct"] = entry.pct
            row["sma_delta"] = row["SMA_mean"] - row["Con_mean"]
            row["SOD1_mean"] = groups.loc["SOD1", gene]
            row["WT_mean"] = groups.loc["WT", gene]
            row["als_delta"] = row["SOD1_mean"] - row["WT_mean"]
            summaries.append(row)
    pd.DataFrame(summaries).to_csv(
        O / "contrasts.csv", index=False, float_format="%.8g"
    )
    pop = sets["current"]
    sd = pd.DataFrame(by_umi).query("set=='current'")
    wt = sd.groupby("interval").n.sum() / len(pop)
    strata = []
    bands = pd.cut(
        pop.total_counts, [0, 1500, 2000, 3000, 5000, 8000, 12000, np.inf], right=False
    )
    weights = bands.value_counts(normalize=True, sort=False)
    for group, part in pop.groupby("group"):
        log = normalise(part)[genes]
        raw = part[genes].div(part.total_counts, axis=0) * 10000
        zlog = log.groupby(bands.loc[part.index], observed=True).mean()
        zraw = raw.groupby(bands.loc[part.index], observed=True).mean()
        assert len(zlog) == len(zraw) == len(weights)
        for g in genes:
            strata.append(
                {
                    "group": group,
                    "gene": g,
                    "mean_log": log[g].mean(),
                    "weighted_log": (zlog[g] * weights).sum(),
                    "mean_CP10k": raw[g].mean(),
                    "weighted_CP10k": (zraw[g] * weights).sum(),
                }
            )
    pd.DataFrame(strata).to_csv(O / "umi_means.csv", index=False, float_format="%.8g")
    for label, part in sd.groupby("group"):
        band = part.set_index("interval")
        print(
            "depth standardised, common thresholds",
            label,
            100 * ((band.strict / band.n) * wt).sum(),
        )
    for method in ["pca", "scvi"]:
        z = pd.DataFrame(rows).query(
            "set=='current' and method==@method and group=='all'"
        )
        assert z.n.sum() == 4087 and z.strict.sum() == 37
    ref = pd.read_csv(H.parents[1] / "review_20261215/markers.csv")
    ref["total"] = ref.cells * ref.mean_log1p_CP10k
    pooled = ref.groupby(["subset", "gene"], as_index=False)[
        ["cells", "detected", "total"]
    ].sum()
    v = result.query(
        "set=='june' and group=='all' and cluster in ['7','other','all']"
    ).copy()
    v["subset"] = v.cluster.replace({"7": "C7"})
    test = v.merge(pooled, on=["subset", "gene"], validate="one_to_one")
    assert len(test) == len(set(allgenes) & set(ref.gene)) * 3
    assert (test.n == test.cells).all() and (test.detected_x == test.detected_y).all()
    assert np.allclose(test["mean"], test.total / test.cells, atol=1e-5)


if __name__ == "__main__":
    if "extract" in sys.argv:
        extract()
    if "counts" in sys.argv:
        counts()
    summarize()
