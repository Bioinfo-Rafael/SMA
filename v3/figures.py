"""Static, headless data figures from the fixed partitions. No model fitting."""

import sys

import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import numpy as np
import pandas as pd
import seaborn as sns

from features import shared_counts, log_expression
from settings import FIRST, FIG, LINEAGES, PLOT_PANELS, RUN, SCOPES, TABLE, save
from states import TAGS

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "figure.facecolor": "white",
        "text.color": "#16344a",
    }
)
COOL = "#007d80"
HOT = "#bf3852"
GREY = "#d7dfe4"


def finish(fig, name):
    fig.savefig(FIG / f"{name}.png", dpi=120, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def read(name):
    return pd.read_csv(TABLE / f"{name}.csv", index_col=0)


def scatter(ax, z, labels, title, numbers=False, grey=False, focus=None):
    ax.set_title(title, pad=9)
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
    if grey:
        ax.scatter(*z.T, c=GREY, s=0.35, linewidths=0, rasterized=True)
    vals = labels.dropna()
    keys = sorted(vals.unique())
    palette = sns.color_palette("husl", len(keys))
    colors = dict(zip(keys, palette))
    if focus is not None:
        colors[focus] = HOT
    order = np.random.default_rng(0).permutation(np.flatnonzero(labels.notna()))
    c = [colors[key] for key in labels.iloc[order]]
    ax.scatter(*z[order].T, c=c, s=0.55 if len(order) > 100000 else 1.2, linewidths=0, alpha=0.87)
    for key in keys:
        if numbers:
            x, y = np.median(z[labels.eq(key).to_numpy()], axis=0)
            ax.text(
                x,
                y,
                str(int(key)),
                fontsize=7 if len(keys) > 50 else 9,
                ha="center",
                va="center",
                color="#142230",
                weight="bold",
                path_effects=[pe.withStroke(linewidth=2, foreground="white")],
            )
        else:
            ax.scatter([], [], color=colors[key], s=19, label=str(key))
    if not numbers:
        ax.legend(
            fontsize=6.9,
            loc="center left",
            bbox_to_anchor=(1, 0.5),
            frameon=False,
            handletextpad=0.2,
        )


def map_figure(first, labels, tag):
    initial = tag == "first"
    study = first.loc[labels.index]
    z = np.load(RUN / f"{'first_harmony' if initial else tag}_umap.npy")
    all_z = np.load(RUN / "first_harmony_umap.npy")
    fig, axes = plt.subplots(2, 3, figsize=(20, 10.2), layout="constrained")
    a = axes.flat
    scatter(a[0], z, labels, "01   Leiden clusters", numbers=True)
    scatter(a[1], z, study.gse, "02   Study")
    scatter(a[2], z, study.group, "03   Model / genotype / intervention")
    if initial:
        scatter(a[3], z, study.annotation, "04   Highest mean marker panel")
        scatter(
            a[4], z, labels.where(first.selected), "05   Selected first-stage clusters", True, True
        )
    else:
        scatter(
            a[3],
            all_z,
            labels.reindex(first.index),
            "04   Stage 2 on the stage 1 embedding",
            True,
            True,
        )
        scatter(
            a[4],
            z,
            study.group.where(study.group.eq("SMA")),
            "05   SMA pool",
            grey=True,
            focus="SMA",
        )
    vals = study.total_counts.to_numpy()
    if initial:
        vals = first[[f"Z_{p}" for p in FIRST]].max(axis=1).to_numpy()
        title = "06   Maximum within-study marker z-score"
    else:
        vals = np.log10(vals)
        title = "06   log10 library total (input scale)"
    im = a[5].scatter(
        *z.T,
        c=vals,
        s=0.7,
        linewidths=0,
        cmap="viridis",
        vmin=np.nanpercentile(vals, 2),
        vmax=np.nanpercentile(vals, 98),
    )
    a[5].set(xticks=[], yticks=[], xlabel="UMAP 1", ylabel="UMAP 2")
    a[5].set_title(title, pad=9)
    fig.colorbar(im, ax=a[5], shrink=0.6)
    fig.suptitle(f"{tag}   /   {len(labels):,} cells and nuclei", fontsize=16, weight="bold")
    finish(fig, tag + "_map")


def heat(df, name, title, fmt="", cmap="YlGnBu", center=None):
    fig, ax = plt.subplots(figsize=(max(7, df.shape[1] * 0.38), max(4, df.shape[0] * 0.30)))
    sns.heatmap(
        df,
        ax=ax,
        cmap=cmap,
        annot=bool(fmt),
        fmt=fmt,
        annot_kws={"fontsize": 6},
        xticklabels=True,
        yticklabels=True,
        center=center,
        cbar_kws={"shrink": 0.6},
    )
    ax.tick_params(axis="both", labelsize=7, length=0)
    ax.set_title(title, pad=15)
    finish(fig, name)


def dot(avg, pct, name, title):
    """Area = detection fraction; color = unscaled average across available cells."""
    fig, ax = plt.subplots(figsize=(max(8, len(avg) * 0.27 + 1), max(4, avg.shape[1] * 0.245 + 1)))
    x, y = np.meshgrid(np.arange(len(avg)), np.arange(avg.shape[1]))
    marker = ax.scatter(
        x, y, c=avg.to_numpy().T, s=115 * pct.to_numpy().T, cmap="magma_r", vmin=0, linewidths=0
    )
    missing = avg.isna().to_numpy().T
    ax.scatter(x[missing], y[missing], s=8, marker="x", linewidths=0.6, c="#879aa5")
    ax.set_xticks(np.arange(len(avg)), avg.index.astype(str), rotation=90)
    ax.set_yticks(np.arange(avg.shape[1]), avg.columns)
    ax.set(xlim=(-0.6, len(avg) - 0.4), ylim=(avg.shape[1] - 0.3, -0.7), xlabel="Cluster")
    ax.tick_params(axis="both", labelsize=7, length=0)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#ecf0f2", linewidth=0.6)
    for f in [0.1, 0.5, 1.0]:
        ax.scatter([], [], s=115 * f, c="#627182", label=f"{f:.0%}")
    ax.legend(
        loc="lower left", bbox_to_anchor=(1.0, 0.01), frameon=False, title="Detected", fontsize=8
    )
    fig.colorbar(marker, ax=ax, shrink=0.42, pad=0.14, label="Mean log1p per 10k")
    ax.set_title(title, pad=15)
    finish(fig, name)


def tracks(x, lab, genes, name, title):
    """Ordered cells, fixed-width bins per cluster; show the max in each bin."""
    groups = sorted(lab.unique())
    bins = 25 if len(groups) > 45 else 55
    chunks = []
    for cl in groups:
        a = x.loc[lab.index[lab == cl], genes].to_numpy(dtype=float)
        split = np.floor(np.linspace(0, len(a) - 1, bins)).astype(int)
        chunks.append(np.fmax.reduceat(a, split, axis=0))
    m = np.vstack(chunks).T
    peak = np.nanmax(m, axis=1)
    y = m / np.maximum(peak[:, None], 1e-8)
    fig, ax = plt.subplots(figsize=(max(12, len(groups) * 0.25), len(genes) * 0.245 + 1.5))
    for i, g in enumerate(genes):
        ax.fill_between(
            np.arange(y.shape[1]),
            -i,
            -i + y[i] * 0.93,
            color=COOL if i % 2 == 0 else "#486bae",
            linewidth=0.3,
        )
    for xx in np.arange(1, len(groups)) * bins:
        ax.axvline(xx, color="#80909c", lw=0.3)
    ax.set_xticks((np.arange(len(groups)) + 0.5) * bins, [str(g) for g in groups], rotation=90)
    ax.set_yticks(-np.arange(len(genes)) + 0.4, [f"{g}  {p:.1f}" for g, p in zip(genes, peak)])
    ax.tick_params(axis="both", labelsize=7, length=0)
    ax.set(
        xlim=(0, y.shape[1]),
        ylim=(-len(genes) + 1, len(genes) * 0 + 1),
        xlabel="Cluster  /  ordered cell bins",
    )
    ax.set_title(title + "   |   Each track scaled to its printed maximum", pad=15)
    finish(fig, name)


def composition(tag):
    fig, axes = plt.subplots(1, 2, figsize=(17, 6), layout="constrained")
    for col, ax in zip(["gse", "group"], axes):
        tab = read(f"{tag}_fraction_{col}")
        tab.plot.bar(
            stacked=True, ax=ax, color=sns.color_palette("husl", len(tab.columns)), width=0.9
        )
        ax.legend(fontsize=7, bbox_to_anchor=(1, 1), frameon=False, loc="upper left")
        ax.set(xlabel="Stage 2 cluster", ylabel="Fraction within cluster", ylim=(0, 1))
        ax.set_title(tag + "   /   " + col)
    finish(fig, tag + "_composition")
    grid = read("trials_" + tag)
    grid.index.name = "cluster"
    heat(
        grid.reset_index().pivot(index="cluster", columns="run", values="jaccard"),
        tag + "_stability",
        tag + "   /   Maximum Jaccard by cluster and setting",
    )


def make(tag):
    first = pd.read_pickle(RUN / "first.pkl")
    initial = tag == "first"
    labels = first.cluster if initial else pd.read_pickle(RUN / f"{tag}.pkl")
    map_figure(first, labels, tag)
    counts = pd.read_pickle(RUN / "panel.pkl").loc[labels.index]
    log = np.log1p(counts.div(first.loc[labels.index, "total_counts"], axis=0) * 10000)
    means = log.groupby(labels).mean()
    pct = counts.gt(0).astype(float).mask(counts.isna()).groupby(labels).mean()
    panels = {"first": FIRST, "lineages": list(LINEAGES)}
    if not initial:
        panels["states"] = [key for key in PLOT_PANELS if key not in FIRST and key not in LINEAGES]
        composition(tag)
    for title, keys in panels.items():
        genes = list(dict.fromkeys(g for k in keys for g in PLOT_PANELS[k]))
        dot(means[genes], pct[genes], tag + "_dot_" + title, tag + "   /   " + title)
        if title != "lineages":
            tracks(log, labels, genes, tag + "_tracks_" + title, tag + "   /   " + title)
        if initial and title == "first":
            keep = read("selection").query("selected").index
            dot(
                means.loc[keep, genes],
                pct.loc[keep, genes],
                "selected_dot",
                "Stage 1   /   selected",
            )
            tracks(
                log, labels[labels.isin(keep)], genes, "selected_tracks", "Stage 1   /   selected"
            )
            heat(
                read("selection")[FIRST],
                "first_scores",
                "Stage 1   /   within-study mean z-score",
                cmap="RdBu_r",
                center=0,
            )
    hist = read("history_" + tag)
    heat(
        hist.drop(columns=["local06_all", "report6_qc"]),
        "trace_" + tag,
        tag + "   /   earlier memberships",
        "d",
    )
    print(tag, "done")


def genes(scope):
    obs = pd.read_pickle(RUN / "first.pkl")
    a = shared_counts(obs[obs.selected & obs.gse.isin(SCOPES[scope])], SCOPES[scope])
    a.X = log_expression(a.X, a.obs.total_counts)
    hvg = read("hvg_" + scope).index[:30].tolist()
    for tag in [t for t in TAGS if t.startswith(scope)]:
        lab = pd.read_pickle(RUN / f"{tag}.pkl")
        markers = read("top100_" + tag)
        top = markers.query("rank<=15").gene.drop_duplicates().tolist()
        for key, panel in [("hvg30", hvg), ("top15", top)]:
            x = a[:, panel].to_df()
            avg = x.groupby(lab).mean()
            det = x.gt(0).groupby(lab).mean()
            save(avg, tag + "_" + key + "_mean")
            save(det, tag + "_" + key + "_detected")
            dot(avg, det, tag + "_" + key, tag + "   /   " + key)
        if not tag.endswith("scvi") and scope != "all11":
            names = ["pca", "harmony", "scvi"]
            for m in names[names.index(tag.split("_")[1]) + 1 :]:
                pair = tag + "_" + scope + "_" + m
                heat(
                    read("cross_" + pair), "cross_" + pair, tag + "   vs   " + scope + "_" + m, "d"
                )
        if tag == "all11_pca":
            heat(
                read("cross_all11_pca_all11_harmony"),
                "cross_all11",
                "all11   /   PCA vs Harmony",
                "d",
            )
        print(tag, "gene panels")


if __name__ == "__main__":
    key = sys.argv[1]
    if key in SCOPES:
        genes(key)
    else:
        make(key)
