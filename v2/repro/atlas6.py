"""Create expression and embedding figures for the two stages of report 6."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb, LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

H = Path(__file__).resolve().parent
T = H / "tables/first6"
D = H.parent / "results/repro/first6"
V = D / "maps"
F = T / "figures"
F.mkdir(exist_ok=True)
ink = "#172e43"
accent = "#126862"
muted = "#506479"
grey = "#c6ced5"
pal = [
    "#1861a1",
    "#249270",
    "#dd4728",
    "#8957af",
    "#b78700",
    "#0089aa",
    "#964643",
    "#8c9f27",
    "#e05d96",
    "#194478",
    "#c56512",
    "#914886",
    "#17694f",
    "#6762c6",
    "#75a8d3",
    "#643323",
    "#409ba1",
    "#c53568",
]
cmap = LinearSegmentedColormap.from_list(
    "mean", ["#edf4f5", "#86c7bd", "#218784", "#0c405c"]
)
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
    }
)


def load(name):
    return pd.read_csv(V / (name + ".csv.gz"), index_col="uid")


first = load("first")
sel = pd.read_csv(T / "selected.csv", index_col="uid")
assert first.loc[sel.index, "cluster"].equals(sel.source)
keep = sorted(sel.source.unique())
maps = {
    "first": first,
    "selected": first.loc[sel.index],
    "pca": load("pca"),
    "scvi": load("scvi"),
}
marker = load("markers")
assert marker.index.equals(first.index)
for m in ["pca", "scvi"]:
    assert maps[m].cluster.equals(sel[m + "_0_15_1"])
    pd.crosstab(sel.source, maps[m].cluster).to_csv(T / f"{m}_source.csv")
rank = pd.read_csv(V / "hvg_rank.csv").gene.tolist()
with np.load(V / "expression.npz") as ar:
    hv = pd.DataFrame(ar["x"], index=ar["uid"], columns=ar["genes"])[rank]
assert hv.index.equals(sel.index) and hv.shape == (4477, 2000)
panels = json.loads((H / "config.json").read_text())["panels"]
state = sum([panels[x] for x in ["homeostatic", "DAM", "complement", "followup"]], [])
names = {
    "first": "01    /    All QC cells",
    "selected": "01    /    Retained clusters",
    "pca": "02    /    PCA + Leiden",
    "scvi": "02    /    scVI + Leiden",
}
sections = {
    "identity": "Selection markers",
    "state": "State markers",
    "hvg": "HVGs    /    ranks 1–30",
}


def color(stage, i):
    if stage in ["first", "selected"]:
        return pal[keep.index(i)] if i in keep else "#8b9ba9"
    return pal[i] if stage == "scvi" else pal[(i + 4) % 18]


def header(f, stage, title, sub, total=None):
    f.text(
        0.035, 0.968, names[stage], weight="bold", color=accent, fontsize=12, va="top"
    )
    f.text(
        0.965,
        0.968,
        f"GSE208629     /     {total or len(maps[stage]):,} cells",
        color=muted,
        ha="right",
        va="top",
        fontsize=10,
    )
    f.text(0.035, 0.918, title, weight="bold", fontsize=18, va="top")
    f.text(0.035, 0.865, sub, fontsize=10, color=muted, va="top")


def save(f, name):
    f.savefig(F / (name + ".png"), dpi=160, facecolor="white")
    plt.close(f)


def blocks(stage):
    labels = maps[stage].cluster
    return [np.where(labels == i)[0] for i in sorted(labels.unique())]


def dots(x, b):
    mean = np.stack([x[i].mean(axis=0) for i in b], 1)
    pct = np.stack([(x[i] > 0).mean(axis=0) for i in b], 1)
    return mean, pct


def tracks(x, groups, colors, height=34, width=110):
    # One column per cell before display resampling. Equal-width cluster panels.
    h = len(x.T)
    maxval = x.max(0)
    out = np.full((h * height, len(groups) * width, 3), 255, dtype="uint8")
    for j, idx in enumerate(groups):
        vals = x[idx].T / np.maximum(maxval[:, None], 1e-9)
        pixels = np.zeros((h, width - 2))
        if len(idx) >= width - 2:
            # Preserve peaks when multiple adjacent cells share one output column.
            pixels = np.maximum.reduceat(
                vals, np.arange(width - 2) * len(idx) // (width - 2), axis=1
            )
        else:
            pixels = vals[:, np.arange(width - 2) * len(idx) // (width - 2)]
        mask = (
            pixels[:, None, :] * (height - 2)
            > np.arange(height - 1, -1, -1)[None, :, None]
        ).reshape(h * height, -1)
        target = out[:, j * width + 1 : (j + 1) * width - 1]
        target[mask] = np.round(np.asarray(to_rgb(colors[j])) * 255).astype("uint8")
        target[height - 1 :: height] = [218, 226, 232]
    return out


def expression(stage, kind):
    data = maps[stage]
    labels = sorted(data.cluster.unique())
    colors = [color(stage, i) for i in labels]
    b = blocks(stage)
    genes = {"identity": list(marker.columns[:31]), "state": state, "hvg": rank[:30]}[
        kind
    ]
    x = (hv if kind == "hvg" else marker).loc[data.index, genes].values
    mean, pct = dots(x, b)
    assert mean.shape == (len(genes), len(b))
    for plot in ["dot", "tracks"]:
        wide = stage == "first"
        w = 21 if wide else (12 if stage == "selected" else 14)
        f = plt.figure(figsize=(w, 11.8 if len(genes) > 20 else 8.6))
        left = 1.62 / w
        ax = f.add_axes([left, 0.105, 1 - left - 1.2 / w, 0.69])
        if plot == "dot":
            header(
                f,
                stage,
                sections[kind] + "    ·    Dot plot",
                "Area = cells expressing the gene.   Color = mean log1p per 10k relative to the highest cluster mean in each row.   Right = row maximum.",
            )
            yy, xx = np.indices(mean.shape)
            size = 235 if len(genes) > 20 else 280
            for j in range(0, len(b), 2):
                ax.axvspan(j - 0.5, j + 0.5, color="#f1f5f7", zorder=0)
            maxval = mean.max(1)
            ax.scatter(
                xx,
                yy,
                s=pct * size,
                c=mean / np.maximum(maxval[:, None], 1e-10),
                cmap=cmap,
                vmin=0,
                vmax=1,
                edgecolors="#497782",
                linewidths=0.24,
            )
            for j, v in enumerate([0.1, 0.25, 0.5, 1]):
                p = f.add_axes([0.12 + 0.086 * j, 0.009, 0.08, 0.052])
                p.scatter([0.15], [0.5], s=size * v, color=accent)
                p.text(0.35, 0.5, f"{v:.0%}", va="center")
                p.set(xlim=(0, 1), ylim=(0, 1))
                p.axis("off")
            cb = f.colorbar(
                mpl.cm.ScalarMappable(cmap=cmap),
                cax=f.add_axes([0.58, 0.036, 0.27, 0.013]),
                orientation="horizontal",
                ticks=[0, 0.5, 1],
            )
            cb.outline.set_visible(False)
        else:
            header(
                f,
                stage,
                sections[kind] + "    ·    Tracks plot",
                "Each strip is one cluster, in input order within each cluster.   Height = log1p per 10k relative to the highest cell in each row.",
            )
            maxval = x.max(0)
            arr = tracks(x, b, colors, 46, 80 if wide else 170)
            ax.imshow(
                arr,
                extent=(-0.5, len(b) - 0.5, len(genes) - 0.5, -0.5),
                aspect="auto",
                interpolation="hanning",
            )
            f.text(
                left,
                0.032,
                "Equal display widths per cluster. Adjacent cells sharing a pixel use their maximum. Right = row maximum.",
                color=muted,
            )
        ax.set(xlim=(-0.5, len(b) - 0.5), ylim=(len(genes) - 0.5, -0.5))
        ax.set_yticks(range(len(genes)), genes, fontsize=9)
        ax.set_xticks(range(len(b)), labels)
        ax.tick_params(length=0, pad=5, labeltop=True, labelbottom=True)
        for j, lab in enumerate(labels):
            ax.add_patch(
                Rectangle((j - 0.46, -0.57), 0.92, 0.07, fc=colors[j], clip_on=False)
            )
        for y, v in enumerate(maxval):
            ax.text(
                len(b) - 0.3,
                y,
                f"{v:.3f}" if v < 0.1 else f"{v:.2f}",
                va="center",
                fontsize=9,
                color=muted,
            )
        for end in {"identity": [7, 13, 21], "state": [4, 11, 14], "hvg": [10, 20]}[
            kind
        ]:
            ax.axhline(end - 0.5, color="#adbdc8", lw=0.8)
        save(f, stage + "_" + kind + "_" + plot)


def scoreplot(stage):
    z = pd.read_csv(T / "initial.csv").set_index("cluster")
    if stage == "selected":
        z = z.loc[keep]
    cols = ["Microglia", "Identity", "Macrophage", "Peripheral"]
    f = plt.figure(figsize=(13, 7 if stage == "selected" else 14))
    header(
        f,
        stage,
        "Selection scores    ·    cluster means",
        "Each column is standardized across all 27,397 cells before averaging.    +1 in two panels or +2 in one panel retains a cluster.",
    )
    for j in range(1 if stage == "selected" else 2):
        tab = z if stage == "selected" else z.iloc[j * 26 : j * 26 + 26]
        ax = f.add_axes(
            [
                0.16 if stage == "selected" else 0.105 + 0.49 * j,
                0.114,
                0.69 if stage == "selected" else 0.365,
                0.665,
            ]
        )
        vals = tab[cols].values
        cm = LinearSegmentedColormap.from_list(
            "scores", ["#4475a1", "#fafbfa", "#8acdc0", "#0e6c65"]
        )
        norm = mpl.colors.TwoSlopeNorm(vmin=-1, vcenter=0, vmax=3)
        ax.imshow(vals, cmap=cm, norm=norm, aspect="auto")
        for (r, c), v in np.ndenumerate(vals):
            ax.text(
                c,
                r,
                f"{v:+.2f}",
                va="center",
                ha="center",
                color="white" if v >= 2.25 or v < -0.74 else ink,
                fontsize=10,
            )
        ax.set_xticks(range(4), cols, fontsize=9)
        ax.xaxis.tick_top()
        ax.set_yticks(
            range(len(tab)),
            [f"{i}   ({n:,})" for i, n in zip(tab.index, tab.n)],
            fontsize=9,
        )
        for ri, (label, idx) in enumerate(zip(ax.get_yticklabels(), tab.index)):
            if idx in keep:
                label.set_color(accent)
                label.set_weight("bold")
                ax.add_patch(
                    Rectangle((-0.5, ri - 0.48), 4, 0.96, ec=accent, fc="none", lw=1.2)
                )
        ax.tick_params(length=0, pad=6)
    f.text(
        0.09, 0.042, "Cluster ID (cells)    /    green outline = retained", color=muted
    )
    cb = f.colorbar(
        mpl.cm.ScalarMappable(norm, cmap=cm),
        cax=f.add_axes([0.59, 0.054, 0.26, 0.014]),
        orientation="horizontal",
        ticks=[-1, 0, 1, 2, 3],
        extend="both",
    )
    cb.outline.set_visible(False)
    save(f, stage + "_scores")


def umap(stage, overlay=False):
    data = maps[stage]
    context = first if overlay else data
    f = plt.figure(figsize=(12, 8))
    title = (
        "Stage 2 labels on the stage 1 UMAP"
        if overlay
        else "UMAP    ·    "
        + (
            "52 clusters, 8 retained"
            if stage == "first"
            else f"{data.cluster.nunique()} clusters"
        )
    )
    sub = (
        "Gray = 22,920 cells outside the selection. Colored = 4,477 cells included in stage 2."
        if overlay or stage == "first"
        else "Coordinates computed on the 4,477 retained cells only. Colors and cluster IDs are specific to this method."
    )
    header(f, stage, title, sub, len(context))
    ax = f.add_axes([0.045, 0.065, 0.665, 0.745])
    if overlay or stage == "first":
        g = context.loc[~context.index.isin(sel.index)]
        ax.scatter(g.u, g.v, s=3, c=grey, lw=0, alpha=0.7)
    ids = keep if stage == "first" else sorted(data.cluster.unique())
    rows = data[data.cluster.isin(ids)].sample(frac=1, random_state=0)
    ax.scatter(
        rows.u,
        rows.v,
        s=6 if overlay or stage == "first" else 8,
        c=[color(stage, i) for i in rows.cluster],
        alpha=0.8,
        lw=0,
    )
    ax.set_aspect("equal")
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2")
    ax.tick_params(length=0)
    ax.set_xticks([])
    ax.set_yticks([])
    if stage == "first" or not overlay:
        for i in ids:
            r = data[data.cluster == i][["u", "v"]]
            mid = r.loc[(r - r.median()).pow(2).sum(axis=1).idxmin()]
            ax.text(
                mid.u,
                mid.v,
                str(i),
                fontsize=8.5,
                ha="center",
                va="center",
                weight="bold",
                bbox=dict(
                    boxstyle="round,pad=.23", fc="white", ec=color(stage, i), alpha=0.93
                ),
            )
    f.text(0.74, 0.772, "Cluster", weight="bold")
    f.text(0.95, 0.772, "Cells", ha="right", weight="bold")
    for j, i in enumerate(ids):
        y = 0.733 - j * min(0.060, 0.61 / max(len(ids) - 1, 1))
        f.add_artist(
            Line2D(
                [0.746],
                [y],
                marker="o",
                markersize=9,
                c=color(stage, i),
                transform=f.transFigure,
            )
        )
        f.text(0.77, y, str(i), va="center")
        f.text(0.95, y, f"{sum(data.cluster == i):,}", ha="right", va="center")
    if overlay or stage == "first":
        f.text(0.74, 0.060, "Outside selection", color=muted)
        f.text(0.95, 0.060, "22,920", ha="right", color=muted)
    save(f, stage + ("_overlay" if overlay else "_umap"))


def overview():
    for stage in ["first", "selected", "pca", "scvi"]:
        expression(stage, "identity")
        if stage in ["first", "selected"]:
            scoreplot(stage)
        else:
            expression(stage, "state")
            expression(stage, "hvg")
            umap(stage, True)
        if stage != "selected":
            umap(stage)


def robustness(m):
    trials = pd.read_csv(T / "stability_trials.csv").query("method==@m")
    series = ["seed", "settings", "extended"] + (["scaled"] if m == "pca" else [])
    fig = plt.figure(figsize=(18, 9))
    header(
        fig,
        m,
        "Stability of each stage 2 cluster",
        "One column per run. Color = best Jaccard index. Dark red cells indicate poor matches. A dot marks each match below 0.60.",
    )
    pos = 0.061
    size = 0.87 / (sum(trials[trials.series == k].run.nunique() for k in series))
    for kind in series:
        sub = trials[trials.series == kind]

        def order(name):
            _, a, b, c = name.split("_")
            return int(a), int(b), float(c)

        runs = sorted(sub.run.unique(), key=order)
        mat = sub.pivot(index="cluster", columns="run", values="j")[runs]
        ax = fig.add_axes([pos, 0.19, size * len(runs), 0.55])
        im = ax.imshow(mat.values, cmap="RdBu", vmin=0, vmax=1, aspect="auto")
        yy, xx = np.where(mat.values < 0.6)
        ax.scatter(xx, yy, s=10, c="black", edgecolors="white", lw=0.45)
        ax.set_yticks(range(len(mat)), mat.index, fontsize=9)
        if kind == "seed":
            ax.set_ylabel("Reference cluster")
        labels = []
        for name in runs:
            _, a, b, c = name.split("_")
            labels.append(
                a
                if kind == "seed"
                else f"{b} / {c}"
                if kind == "settings"
                else f"{a} / {b} / {c}"
            )
        ax.set_xticks(range(len(runs)), labels, rotation=90, fontsize=8)
        ax.tick_params(length=0)
        ax.set_title(
            {
                "seed": "Seed",
                "settings": "k / resolution",
                "extended": "Dimensions / k / resolution",
                "scaled": "Scaled PCA    ·    dimensions / k / resolution",
            }[kind],
            fontsize=11,
            pad=10,
        )
        pos += size * len(runs) + 0.022
    fig.colorbar(
        im, cax=fig.add_axes([0.38, 0.062, 0.24, 0.018]), orientation="horizontal"
    )
    save(fig, m + "_stability")


def distributions():
    scores = pd.read_csv(D / "scores.csv.gz", index_col="uid").loc[first.index]
    z = (scores - scores.mean()) / scores.std(ddof=0)
    check = pd.read_csv(T / "initial.csv", index_col=0)
    assert np.allclose(
        z.groupby(first.cluster).mean(), check[list(scores)], atol=0.00001
    )
    f = plt.figure(figsize=(14, 8))
    header(
        f,
        "selected",
        "Selection scores    ·    individual cells",
        "Boxes = median and middle 50%. Whiskers = 5th to 95th percentile. Teal diamonds = means used for selection. Dashed lines = thresholds.",
    )
    for col, key in enumerate(scores):
        ax = f.add_axes([0.09 + col * 0.229, 0.136, 0.201, 0.61])
        for j, i in enumerate(keep):
            vals = z.loc[first.cluster == i, key]
            ax.boxplot(
                [vals],
                positions=[j],
                vert=False,
                showfliers=False,
                whis=[5, 95],
                widths=0.50,
                patch_artist=True,
                boxprops={"facecolor": "#c2dfe8", "edgecolor": ink},
                medianprops={"color": ink},
            )
            ax.scatter(vals.mean(), j, s=30, c=accent, marker="D", zorder=5)
        for x in [1, 2]:
            ax.axvline(x, ls="--", lw=1, color="#c67446", zorder=0)
        ax.set(xlim=(-2, 12 if col == 3 else 5), ylim=(7.6, -0.6))
        ax.set_yticks(range(8), keep if col == 0 else [])
        ax.set_title(key, pad=9)
        ax.grid(axis="y", color="#e3e9eb")
        ax.set_xlabel("z score")
    save(f, "selected_distributions")


def first_all():
    import colorsys

    f = plt.figure(figsize=(15, 11))
    header(
        f,
        "first",
        "UMAP    ·    all 52 clusters",
        "Numbers mark the closest cell to the median coordinates in each cluster. Bold entries in the key are retained for stage 2.",
    )
    ax = f.add_axes([0.025, 0.05, 0.65, 0.76])
    colors = {
        i: (
            color("first", i)
            if i in keep
            else colorsys.hsv_to_rgb(
                (i * 0.61803) % 1, 0.45 + 0.12 * (i % 4), 0.57 + 0.09 * (i % 5)
            )
        )
        for i in range(52)
    }
    rows = first.sample(frac=1, random_state=0)
    ax.scatter(
        rows.u, rows.v, c=[colors[i] for i in rows.cluster], s=5, alpha=0.8, lw=0
    )
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2")
    f.canvas.draw()
    seen = []
    for i, r in first.groupby("cluster"):
        pos = r[["u", "v"]]
        center = pos.loc[(pos - pos.median()).pow(2).sum(axis=1).idxmin()]
        point = ax.transData.transform(center)
        for radius in range(0, 160, 7):
            offsets = [
                np.array([np.cos(t), np.sin(t)]) * radius
                for t in np.arange(0, 2 * np.pi, 0.36)
            ]
            shift = next(
                (
                    d
                    for d in offsets
                    if all(np.linalg.norm(point + d - other) > 24 for other in seen)
                ),
                None,
            )
            if shift is not None:
                break
        seen.append(point + shift)
        ax.annotate(
            str(i),
            xy=center.values,
            xytext=shift * 72 / f.dpi,
            textcoords="offset points",
            ha="center",
            va="center",
            fontsize=8.5,
            weight="bold",
            bbox=dict(boxstyle="round,pad=.22", ec=colors[i], fc="white", alpha=0.94),
            arrowprops=dict(arrowstyle="-", lw=0.7, color=ink),
        )
        x = 0.705 + (i // 26) * 0.14
        y = 0.772 - (i % 26) * 0.027
        f.add_artist(
            Line2D(
                [x], [y], marker="o", markersize=9, c=colors[i], transform=f.transFigure
            )
        )
        f.text(
            x + 0.014,
            y,
            f"{i:2}      {len(r):,}",
            weight="bold" if i in keep else "normal",
            va="center",
            color=accent if i in keep else ink,
        )
    for x in [0.705, 0.845]:
        f.text(x, 0.8, "ID      Cells", weight="bold")
    save(f, "first_all_umap")


if __name__ == "__main__":
    first_all()
    distributions()
    for name in ["pca", "scvi"]:
        robustness(name)
    overview()
