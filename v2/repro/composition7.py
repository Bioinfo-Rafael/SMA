"""Compare origins on the fixed report 7 UMAPs after omitting first-pass 18 and 41."""

from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

TABLES = Path(__file__).resolve().parent / "tables"
OUT = TABLES / "seven"
FIG = OUT / "figures"
INK = "#142E46"
PALETTE = [
    "#3870BD",
    "#CE4A2C",
    "#3C995A",
    "#9551AC",
    "#C9850C",
    "#087F84",
    "#B44B7B",
    "#7389AD",
    "#703C24",
    "#76A10D",
    "#444392",
    "#00A4BF",
    "#E16F92",
]
SMA = "#CE4126"
CONTROL = "#B8C4CF"
REF = "s0_k15_r1.0"


def load(method, meta):
    base = OUT / f"neither_{method}"
    umap = pd.read_csv(f"{base}_map.csv.gz", index_col="uid")
    labels = pd.read_csv(f"{base}_labels.csv.gz", index_col="uid", usecols=["uid", REF])
    assert umap.index.equals(meta.index) and umap.cluster.equals(labels[REF])
    assert np.isfinite(umap[["u", "v"]]).all().all()
    return umap.join(meta[["group"]], validate="one_to_one")


def composition(m, method):
    q = pd.crosstab(m.cluster, m.group).rename(columns={"SMA": "sma", "Con": "control"})
    q["n"] = q.sma + q.control
    q["sma_pct"] = q.sma / q.n * 100
    q["control_pct"] = q.control / q.n * 100
    q["pct_of_sma"] = q.sma / q.sma.sum() * 100
    q["pct_of_control"] = q.control / q.control.sum() * 100
    q["ratio"] = q.pct_of_sma / q.pct_of_control
    q["majority"] = np.select(
        [q.sma > q.control, q.sma < q.control], ["SMA", "Control"], "Tie"
    )
    q["higher_fraction"] = np.select(
        [q.ratio > 1, q.ratio < 1], ["SMA", "Control"], "Tie"
    )
    prev = (
        pd.read_csv(OUT / f"{method}_clusters.csv")
        .query("tag == 'neither'")
        .set_index("cluster")
    )
    assert q.index.equals(prev.index)
    assert q.sma.equals(prev.sma) and q.control.equals(prev.con)
    assert np.allclose(q.ratio, prev.fold)
    q = q[
        [
            "n",
            "sma",
            "control",
            "sma_pct",
            "control_pct",
            "majority",
            "pct_of_sma",
            "pct_of_control",
            "ratio",
            "higher_fraction",
        ]
    ]
    q.to_csv(OUT / f"neither_{method}_composition.csv", float_format="%.7f")
    return q.sort_values("ratio", ascending=False)


def plot(m, method, by_group):
    name = {"pca": "PCA", "scvi": "scVI"}[method]
    f = plt.figure(figsize=(8, 7.2), facecolor="white")
    ax = f.add_axes([0.035, 0.084, 0.93, 0.78])
    ax.set_aspect("equal")
    ax.axis("off")
    for label, gen in m[["u", "v"]].items():
        low, high = gen.min(), gen.max()
        delta = 0.05 * (high - low)
        (ax.set_xlim if label == "u" else ax.set_ylim)(low - delta, high + delta)
    title = "SMA cells" if by_group else "Leiden clusters"
    f.text(
        0.5,
        0.948,
        f"{name}   /   {title}",
        ha="center",
        fontsize=21,
        weight="bold",
        color=INK,
    )
    f.text(
        0.5,
        0.903,
        "Excluding first-pass 18 and 41    •    4,087 cells",
        ha="center",
        fontsize=13,
        color="#456078",
    )
    if by_group:
        handles = []
        for key, color, label in [("Con", CONTROL, "Control"), ("SMA", SMA, "SMA")]:
            cells = m[m.group == key]
            ax.scatter(cells.u, cells.v, c=color, s=11, alpha=0.82, lw=0)
            handles.append(
                Line2D(
                    [],
                    [],
                    marker="o",
                    color=color,
                    ms=9,
                    ls="",
                    label=f"{label}   {len(cells):,}",
                )
            )
        f.legend(
            handles=handles[::-1],
            loc="lower center",
            bbox_to_anchor=(0.5, 0.012),
            frameon=False,
            ncol=2,
            fontsize=13,
            labelcolor=INK,
        )
    else:
        cells = m.sample(frac=1, random_state=0)
        ax.scatter(
            cells.u,
            cells.v,
            c=[PALETTE[i] for i in cells.cluster],
            s=11,
            alpha=0.89,
            lw=0,
        )
        for cl, cells in m.groupby("cluster"):
            xy = cells[["u", "v"]]
            center = xy.loc[(xy - xy.median()).pow(2).sum(axis=1).idxmin()]
            # Keep small clusters visible on the fixed report 7 layout.
            offsets = {11: (-10, -33), 12: (23, -28)} if method == "scvi" else {}
            ax.annotate(
                str(cl),
                xy=tuple(center),
                xytext=offsets.get(cl, (0, 0)),
                textcoords="offset points",
                arrowprops={"arrowstyle": "-", "color": INK, "lw": 1}
                if cl in offsets
                else None,
                color=INK,
                fontsize=12,
                weight="bold",
                ha="center",
                va="center",
                bbox={
                    "boxstyle": "circle,pad=.26",
                    "fc": "white",
                    "ec": PALETTE[cl],
                    "lw": 1.8,
                    "alpha": 0.96,
                },
            )
        f.text(
            0.5,
            0.043,
            f"{m.cluster.nunique()} clusters    •    k = 15    •    resolution = 1.0    •    seed = 0",
            ha="center",
            color=INK,
            fontsize=13,
        )
    kind = "sma" if by_group else "clusters"
    f.savefig(FIG / f"neither_{method}_{kind}.png", dpi=185)
    plt.close(f)


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    selected = pd.read_csv(TABLES / "first6/selected.csv", index_col="uid")
    meta = selected[~selected.source.isin([18, 41])]
    assert meta.index.is_unique and meta.group.value_counts().to_dict() == {
        "SMA": 2467,
        "Con": 1620,
    }
    maps = {}
    for method in ["pca", "scvi"]:
        m = load(method, meta)
        maps[method] = m
        q = composition(m, method)
        print(method, q.round(2).to_string())
        for by_group in (True, False):
            plot(m, method, by_group)
    counts = pd.crosstab(
        maps["pca"].cluster, maps["scvi"].cluster, rownames=["PCA"], colnames=["scVI"]
    )
    assert counts.values.sum() == 4087
    counts.to_csv(OUT / "neither_pca_by_scvi.csv")
