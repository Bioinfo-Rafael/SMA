"""Compact figures for report 7. Dot area is the fraction detected, color the row-relative mean."""

import matplotlib as mpl

mpl.use("Agg")
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

H = Path(__file__).resolve().parent
T = H / "tables/seven"
F = T / "figures"
F.mkdir(exist_ok=True)
S = H / "tables/first6"
meta = pd.read_csv(S / "selected.csv", index_col="uid")
tags = ["all", "no18", "no41", "neither"]
names = ["All 8 clusters", "Exclude 18", "Exclude 41", "Exclude 18 + 41"]
blue = "#16324a"
green = "#087d75"
coral = "#ca492d"
colors = ["#1579a5", "#9b5d9c", "#e78623", "#50867a"]
cmap = LinearSegmentedColormap.from_list("sea", ["#edf5fb", "#46b7a5", "#093855"])
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": blue,
        "xtick.color": blue,
        "ytick.color": blue,
        "axes.titlecolor": blue,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)


def title(f, head, sub):
    f.text(0.04, 0.96, head, fontsize=18, weight="bold", va="top")
    f.text(0.04, 0.913, sub, fontsize=11, va="top", color="#476278")


def save(f, key):
    f.savefig(F / f"{key}.png", dpi=155, bbox_inches="tight", pad_inches=0.26)
    plt.close(f)


def origins():
    f = plt.figure(figsize=(14, 9))
    title(
        f,
        "Report 6    /    Which cells entered via cluster 41?",
        "Fixed UMAPs from report 6. Colors follow the same cell IDs across both stages.",
    )
    for i, file in enumerate(["first", "scvi"]):
        data = pd.read_csv(H / f"frozen6/first6/maps/{file}.csv.gz", index_col=0)
        ax = f.add_axes([0.02 + 0.48 * i, 0.44, 0.46, 0.38])
        ax.set_title(
            ["Stage 1    /    27,397 cells", "Stage 2    /    4,477 cells, scVI"][i],
            weight="bold",
        )
        ax.scatter(data.u, data.v, s=3, c="#cbd5df", lw=0)
        for c, col in zip(
            [9, 13, 15, 16, 17], ["#2278ad", "#b358ae", "#c79310", "#e24429", "#08786e"]
        ):
            rows = data.loc[meta.index[meta.scvi_0_15_1 == c]]
            ax.scatter(
                rows.u, rows.v, s=10, color=col, lw=0, label=f"{c}   (n={len(rows)})"
            )
        ax.axis("off")
        ax.set_aspect("equal")
    f.legend(
        *ax.get_legend_handles_labels(),
        loc="center",
        bbox_to_anchor=(0.5, 0.422),
        ncol=5,
        frameon=False,
        markerscale=2,
    )
    tab = pd.read_csv(T / "lineage_detection.csv", index_col=0).loc[
        [2, 9, 13, 15, 16, 17],
        [
            "P2ry12",
            "Fcrls",
            "Tmem119",
            "C1qa",
            "Pf4",
            "Ccr2",
            "Lyz2",
            "Ms4a7",
            "S100a8",
            "S100a9",
            "Lcn2",
            "Retnlg",
            "Cd3d",
            "Trac",
            "Nkg7",
            "Mpz",
            "Pmp22",
        ],
    ]
    ax = f.add_axes([0.09, 0.108, 0.87, 0.23])
    ax.imshow(tab, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(tab.shape[1]), tab.columns, rotation=35, ha="right")
    ax.set_yticks(range(len(tab)), ["scVI " + str(i) for i in tab.index])
    for (i, j), v in np.ndenumerate(tab.values):
        ax.text(
            j,
            i,
            f"{v:.0%}",
            ha="center",
            va="center",
            fontsize=9,
            color="white" if v > 0.57 else blue,
        )
    ax.set_title("Fraction of cells with at least 1 UMI", fontsize=11)
    save(f, "origin")


def dots(method, extra=False):
    labels = ["5 cells", "41 cells (1%)"] if extra else names
    keys = ["neither", "min1pct"] if extra else tags
    f, axs = plt.subplots(1 if extra else 2, 2, figsize=(16, 11 if extra else 18))
    f.subplots_adjust(
        left=0.092,
        right=0.98,
        top=0.8 if extra else 0.85,
        bottom=0.09,
        wspace=0.26,
        hspace=0.22,
    )
    title(
        f,
        method
        + (
            "    /    Exclude 18 + 41, minimum detection for top 30 HVGs"
            if extra
            else "    /    Top 30 HVGs per inclusion rule"
        ),
        "Area = fraction detected. Color = mean log1p per 10k divided by the highest cluster mean for that gene. Columns = new cluster IDs.",
    )
    for a, tag, name in zip(axs.flat, keys, labels):
        m = pd.read_csv(T / f"{tag}_{method}_map.csv.gz", index_col="uid")
        val = pd.read_csv(T / f"{tag}_top30.csv.gz", index_col="uid").loc[m.index]
        mean = val.groupby(m.cluster).mean().T
        frac = val.gt(0).groupby(m.cluster).mean().T
        yy, xx = np.indices(mean.shape)
        for j in range(0, mean.shape[1], 2):
            a.axvspan(j - 0.5, j + 0.5, color="#f1f4f6", zorder=0)
        a.scatter(
            xx,
            yy,
            s=frac * 202,
            c=mean.values / mean.max(axis=1).values[:, None],
            cmap=cmap,
            vmin=0,
            vmax=1,
            lw=0.3,
            ec="#31697c",
        )
        a.set(xlim=(-0.5, mean.shape[1] - 0.5), ylim=(29.5, -0.5))
        a.set_yticks(range(30), mean.index, fontsize=9)
        a.set_xticks(range(mean.shape[1]), mean.columns)
        a.tick_params(labeltop=True)
        a.set_title(name + f"    /    n = {len(m):,}", weight="bold", pad=13)
    for i, v in enumerate([0.1, 0.25, 0.5, 1]):
        a = f.add_axes([0.17 + 0.08 * i, 0.008, 0.08, 0.04])
        a.scatter([0.15], [0.5], s=v * 202, color=green)
        a.text(0.35, 0.5, f"{v:.0%}", va="center")
        a.set(xlim=(0, 1), ylim=(0, 1))
        a.axis("off")
    f.colorbar(
        mpl.cm.ScalarMappable(cmap=cmap),
        cax=f.add_axes([0.57, 0.028, 0.24, 0.009]),
        orientation="horizontal",
        ticks=[0, 0.5, 1],
    )
    save(f, method + ("_floor" if extra else "_top30"))


def maps(method):
    f, axs = plt.subplots(2, 2, figsize=(14, 11))
    f.subplots_adjust(
        left=0.03, right=0.97, top=0.84, bottom=0.08, wspace=0.02, hspace=0.12
    )
    title(
        f,
        method + "    /    Fate of the original 238 cells",
        "Embeddings fitted independently. Orange marks the same 238 cells in every panel. Teal marks other cells in their best matching cluster.",
    )
    hits = pd.read_csv(T / f"{method}_targets.csv").query("source==2").set_index("tag")
    for ax, name, tag in zip(axs.flat, names, tags):
        m = pd.read_csv(T / f"{tag}_{method}_map.csv.gz", index_col="uid")
        keep = meta.loc[m.index].scvi_0_15_1.eq(2)
        best = m.cluster == hits.loc[tag, "best"]
        for ix, col, s in [
            (~keep & ~best, "#bdccd8", 4),
            (~keep & best, green, 11),
            (keep, coral, 8),
        ]:
            ax.scatter(m.u[ix], m.v[ix], s=s, color=col, alpha=0.84, lw=0)
        ax.axis("off")
        ax.set_aspect("equal")
        ax.set_title(
            f"{name}   /   cluster {int(hits.loc[tag, 'best'])}   /   J = {hits.loc[tag, 'j']:.3f}",
            weight="bold",
            fontsize=11,
        )
    f.legend(
        handles=[
            Line2D([], [], marker="o", ls="", color=c, label=l)
            for c, l in [
                (coral, "Report 6 scVI 2"),
                (green, "Other cells in best match"),
                ("#bdccd8", "Remaining cells"),
            ]
        ],
        ncol=3,
        loc="lower center",
        frameon=False,
    )
    save(f, method + "_maps")


def clusters(method):
    f, axs = plt.subplots(2, 2, figsize=(14, 12))
    f.subplots_adjust(
        left=0.04, right=0.96, top=0.84, bottom=0.035, wspace=0.08, hspace=0.15
    )
    title(
        f,
        method + "    /    New Leiden clusters",
        "Independent UMAPs. Cluster IDs and colors are local to each panel. Neighbors = 15, resolution = 1, seed = 0.",
    )
    for ax, name, tag in zip(axs.flat, names, tags):
        m = pd.read_csv(T / f"{tag}_{method}_map.csv.gz", index_col="uid")
        for cluster, data in m.groupby("cluster"):
            color = mpl.colormaps["tab20"]((cluster * 7) % 20)
            ax.scatter(data.u, data.v, s=6, color=color, lw=0)
            coord = data[["u", "v"]]
            center = coord.loc[(coord - coord.median()).pow(2).sum(axis=1).idxmin()]
            ax.text(
                *center,
                str(cluster),
                ha="center",
                va="center",
                weight="bold",
                fontsize=9,
                bbox={
                    "boxstyle": "round,pad=0.16",
                    "fc": "white",
                    "ec": color,
                    "alpha": 0.92,
                },
            )
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(
            f"{name}    /    {len(m):,} cells, {m.cluster.nunique()} clusters",
            weight="bold",
        )
    save(f, method + "_clusters")


def tune(method):
    df = pd.read_csv(T / f"{method}_grid.csv")
    f, axs = plt.subplots(1, 2, figsize=(15, 6))
    f.subplots_adjust(top=0.73, bottom=0.18, wspace=0.31, left=0.11, right=0.99)
    title(
        f,
        method + "    /    Stability across five seeds",
        "Columns show neighbors / Leiden resolution. Numbers compare all cells (left) or the report 6 scVI 2 subset (right).",
    )
    for ax, key, head in zip(
        axs,
        ["ari_median", "J_min"],
        ["Median pairwise ARI", "Lowest Jaccard index across seeds"],
    ):
        m = df.pivot(index="tag", columns=["k", "res"], values=key).loc[tags]
        ax.imshow(m, aspect="auto", vmin=0.4, vmax=0.9, cmap=cmap)
        ax.set_xticks(
            range(9), [f"{k}/{r:g}" for k, r in m.columns], rotation=45, ha="right"
        )
        ax.set_yticks(range(4), names)
        ax.set_title(head, pad=12)
        for (i, j), v in np.ndenumerate(m.values):
            ax.text(
                j,
                i,
                f"{v:.2f}",
                ha="center",
                va="center",
                color="white" if v > 0.71 else blue,
            )
    save(f, method + "_tuning")


if __name__ == "__main__":
    origins()
    for method in sys.argv[1:] or ["pca", "scvi"]:
        dots(method)
        dots(method, extra=True)
        clusters(method)
        maps(method)
        tune(method)
