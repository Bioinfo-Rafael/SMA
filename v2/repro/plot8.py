"""Make report 8 dot plots and cross-method figures from committed summary tables."""

import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

T = Path(__file__).resolve().parent / "tables/eight"
F = T / "figures"
F.mkdir(exist_ok=True)
P = json.loads((T / "panels.json").read_text())
D = pd.read_csv(T / "expression.csv.gz")
DE = pd.read_csv(T / "top15.csv")
ID = pd.read_csv(T / "identity.csv").query("group=='all'")
names = {"pca": "PCA", "scvi": "scVI"}
chosen = {"pca": [8, 11, 5], "scvi": [1, 3]}
ink = "#18334c"
sub = "#496278"
accent = "#b64728"
blue = LinearSegmentedColormap.from_list(
    "blue", ["#edf3f8", "#9adbd2", "#279a9b", "#124569"]
)
mpl.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.titlecolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)


def save(f, k):
    f.savefig(
        F / f"{k}.png", dpi=154, facecolor="white", bbox_inches="tight", pad_inches=0.18
    )
    plt.close(f)


def dots(method, key, groups, title, target=None):
    d = D[(D.method == method) & (D.cluster != "side")].copy()
    d.cluster = d.cluster.astype(int)
    n = d.cluster.nunique()
    info = ID[(ID.method == method) & (ID.cluster != "side")].copy()
    pop = info.set_index(info.cluster.astype(int)).n
    genes = [g for group in groups.values() for g in group]
    means = d.pivot(index="cluster", columns="gene", values="mean")[genes]
    pct = d.pivot(index="cluster", columns="gene", values="pct")[genes]
    assert means.notna().all().all() and pct.notna().all().all()
    m = len(genes)
    width = max(10.0, 0.448 * m + 2.2)
    f = plt.figure(figsize=(width, 8.2))
    ax = f.add_axes([1.50 / width, 0.276, 1 - 1.77 / width, 0.525])
    f.text(
        0.035,
        0.96,
        names[method] + "    /    " + title,
        weight="bold",
        size=16,
        va="top",
    )
    f.text(
        0.035,
        0.904,
        "4,087 cells    •    First-pass 18 and 41 excluded    •    k = 15, resolution = 1, seed = 0",
        size=10,
        color=sub,
    )
    which = (
        ([10, 0, 7] if method == "pca" else [10, 0, 6])
        if target == -1
        else ([target] if target is not None else chosen[method])
    )
    for i in range(n):
        ax.axhspan(
            i - 0.5,
            i + 0.5,
            color="#ffede2" if i in which else ("#f2f5f8" if i % 2 == 0 else "#ffffff"),
            lw=0,
        )
    y, x = np.indices(means.shape)
    colors = means.values / np.maximum(1e-12, means.max().values)
    ax.scatter(
        x,
        y,
        s=pct.values * 2.96,
        c=colors,
        cmap=blue,
        vmin=0,
        vmax=1,
        edgecolor="#386581",
        lw=0.38,
    )
    ax.set(xlim=(-0.5, m - 0.5), ylim=(n - 0.5, -0.5))
    ax.set_yticks(range(n), [f"{i}    ({pop[i]})" for i in range(n)])
    for i, lab in enumerate(ax.get_yticklabels()):
        if i in which:
            lab.set_color(accent)
            lab.set_weight("bold")
    ax.set_xticks(
        range(m), genes, rotation=60, ha="right", rotation_mode="anchor", fontsize=10.5
    )
    prev = 0
    for label, gs in groups.items():
        if prev:
            ax.axvline(prev - 0.5, color="#bacbd5", lw=0.8)
        ax.text(
            prev + (len(gs) - 1) / 2,
            1.038,
            label,
            ha="center",
            va="bottom",
            fontsize=9.4 if m > 24 else 10.5,
            weight="bold",
            transform=ax.get_xaxis_transform(),
        )
        ax.plot(
            [prev - 0.39, prev + len(gs) - 0.61],
            [1.015] * 2,
            transform=ax.get_xaxis_transform(),
            clip_on=False,
            c="#7694a4",
            lw=1,
        )
        prev += len(gs)
    ax.text(
        -0.7,
        1.038,
        "ID    (n)",
        ha="right",
        va="bottom",
        size=10,
        transform=ax.get_xaxis_transform(),
    )
    legend = f.add_axes([0.04, 0.015, 0.44, 0.105])
    legend.set(xlim=(0, 1), ylim=(0, 1))
    legend.text(0, 0.78, "Cells with ≥1 UMI", fontsize=10.5)
    for i, v in enumerate([0.05, 0.25, 0.5, 0.75, 1]):
        legend.scatter(
            0.03 + 0.195 * i, 0.31, s=v * 296, c="#22888c", lw=0.3, ec="#386581"
        )
        legend.text(0.074 + 0.195 * i, 0.31, f"{v:.0%}", size=9, va="center")
    legend.axis("off")
    f.text(0.55, 0.10, "Mean log1p per 10k / maximum for each gene", size=10)
    f.colorbar(
        mpl.cm.ScalarMappable(cmap=blue, norm=mpl.colors.Normalize(0, 1)),
        cax=f.add_axes([0.55, 0.055, 0.39, 0.022]),
        orientation="horizontal",
        ticks=[0, 0.25, 0.5, 0.75, 1],
    )
    save(f, f"{method}_{key}")


def panels(method):
    dots(method, "selection", P["selection"], "First-pass selection markers")
    dots(method, "state", P["state"], "Follow-up markers")
    items = list(P["other"].items())
    for key, gs, title in [
        ("neural", items[:9], "Other CNS and peripheral lineages"),
        ("blood", items[9:], "Other immune and blood lineages"),
    ]:
        dots(method, key, dict(gs), title)
    dots(method, "paper", P["paper"], "Published subtypes in GSE208629")
    for c in range(12 if method == "pca" else 13):
        genes = (
            DE[(DE.method == method) & (DE.cluster == str(c))]
            .sort_values("rank")
            .gene.tolist()
        )
        assert len(genes) == 15
        dots(
            method,
            f"de_{c:02}",
            {
                "Higher expression in the highlighted cluster, ranked by Wilcoxon score": genes
            },
            f"Cluster {c} versus all other cells",
            c,
        )
    genes = (
        DE[(DE.method == method) & (DE.cluster == "side")]
        .sort_values("rank")
        .gene.tolist()
    )
    dots(
        method,
        "de_side",
        {"Genes ranked for the three clusters together versus all other cells": genes},
        "Three-cluster partition",
        target=-1,
    )


def agreement():
    pairs = (
        pd.read_csv(T / "pairs.csv")
        .query("pca!='side'")
        .astype({"pca": int, "scvi": int})
    )
    rows = [10, 0, 7, 11, 8, 5, 6, 9, 4, 3, 1, 2]
    cols = [10, 0, 6, 3, 1, 7, 9, 8, 2, 4, 5, 12, 11]
    f, axs = plt.subplots(1, 2, figsize=(16, 8))
    f.subplots_adjust(left=0.06, right=0.99, top=0.78, bottom=0.105, wspace=0.19)
    f.text(
        0.036,
        0.948,
        "PCA   ×   scVI    /    Which cells and genes overlap?",
        weight="bold",
        fontsize=18,
    )
    f.text(
        0.036,
        0.896,
        "Rows = PCA, columns = scVI. The first three rows and columns mark the proposed partition. Blank = 0.",
        size=12,
        color=sub,
    )
    for ax, col, label in zip(
        axs,
        ["shared", "top15_shared"],
        [
            "Shared cells   /   color = Jaccard index",
            "Shared top 15 genes   /   color = count",
        ],
    ):

        def table(key):
            return (
                pairs.pivot(index="pca", columns="scvi", values=key)
                .loc[rows, cols]
                .values
            )

        data = table(col)
        values = table("jaccard") if col == "shared" else data / 15
        ax.imshow(values, vmin=0, vmax=1, cmap=blue, aspect="auto")
        ax.set_xticks(range(len(cols)), cols)
        ax.set_yticks(range(len(rows)), rows)
        ax.xaxis.tick_top()
        ax.set_title(label, size=13, weight="bold", pad=12)
        ax.set_xlabel("scVI cluster", color=sub)
        ax.set_ylabel("PCA cluster", color=sub)
        for (i, j), v in np.ndenumerate(data):
            if v:
                ax.text(
                    j,
                    i,
                    str(v),
                    ha="center",
                    va="center",
                    color="white" if values[i, j] > 0.55 else ink,
                    fontsize=10,
                )
        ax.add_patch(
            mpl.patches.Rectangle(
                (-0.48, -0.48), 2.96, 2.96, fill=False, ec=accent, lw=2
            )
        )
    save(f, "pairs")


def split():
    meta = pd.read_csv(T / "cells.csv.gz", index_col="uid")
    f, axs = plt.subplots(2, 3, figsize=(15, 9.3))
    f.subplots_adjust(
        left=0.03, right=0.99, top=0.815, bottom=0.12, wspace=0.01, hspace=0.16
    )
    f.text(0.035, 0.95, "The same cells across two embeddings", weight="bold", size=18)
    f.text(
        0.035,
        0.907,
        "Orange = proposed three clusters. For depth and mitochondrial fraction, both rows use the same scales.",
        size=11,
        color=sub,
    )
    for row, method in enumerate(["pca", "scvi"]):
        mp = pd.read_csv(
            T.parent / f"seven/neither_{method}_map.csv.gz", index_col="uid"
        )
        assert mp.index.equals(meta.index)
        for j, ax in enumerate(axs[row]):
            if j == 0:
                ix = meta[method + "_side"]
                ax.scatter(
                    mp.u, mp.v, c=np.where(ix, "#d85632", "#b4c6d3"), s=4.3, lw=0
                )
                name = "10, 0, 7" if method == "pca" else "10, 0, 6"
                ax.set_title(names[method] + "   /   " + name, weight="bold")
            else:
                col = "total_counts" if j == 1 else "pct_counts_mt"
                vals = meta[col]
                norm = (
                    mpl.colors.LogNorm(1000, 12000)
                    if j == 1
                    else mpl.colors.Normalize(0, 15)
                )
                dots = ax.scatter(
                    mp.u,
                    mp.v,
                    c=vals,
                    cmap="viridis" if j == 1 else "magma",
                    norm=norm,
                    s=4.6,
                    lw=0,
                )
                ax.set_title(
                    names[method]
                    + "   /   "
                    + ("Total UMI" if j == 1 else "Mitochondrial UMI (%)"),
                    weight="bold",
                )
                if row == 1:
                    ticks = (
                        [1000, 2000, 4000, 8000, 12000] if j == 1 else [0, 5, 10, 15]
                    )
                    cb = f.colorbar(
                        dots,
                        cax=f.add_axes([0.39 if j == 1 else 0.71, 0.07, 0.24, 0.016]),
                        orientation="horizontal",
                        ticks=ticks,
                        extend="max" if j == 1 else "neither",
                    )
                    cb.ax.set_xticks(ticks, [str(v) for v in ticks])
                    cb.ax.minorticks_off()
            ax.axis("off")
            ax.set_aspect("equal")
    save(f, "split")


if __name__ == "__main__":
    agreement()
    split()
    for method in names:
        panels(method)
