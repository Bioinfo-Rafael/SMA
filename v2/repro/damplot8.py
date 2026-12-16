"""Pooled cluster expression and one-versus-rest differences for report 8."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from dam8 import O, genes, normalise
from matplotlib.colors import LinearSegmentedColormap

src = pd.read_csv(O / "genes.csv")
joint = pd.read_csv(O / "joint.csv")
ink = "#16354a"
cool = "#067774"
tone = LinearSegmentedColormap.from_list(
    "scale", ["#edf4fb", "#70ccc0", "#166893", "#142953"]
)
diff = LinearSegmentedColormap.from_list("delta", ["#2074ac", "#f7f7f5", "#c64a28"])
mpl.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)
rows = []


def tracks(method, title, ids, sizes, means, pct):
    """Keep one or more whole pixels per cell, including isolated detections."""
    df = pd.read_csv(O / "counts.csv.gz", index_col="uid")
    df = df[df.study.eq("GSE208629") & df[method].notna()].sort_index()
    assert df.index.is_unique and len(df) == sizes.sum()
    y = normalise(df)[genes]
    assert y.min().min() >= 0 and y.max().max() <= 7
    rng = np.random.default_rng(0)
    # Widen small clusters so the header and individual cells stay legible.
    repeats = np.ceil(220 / sizes).astype(int)
    widths = sizes * repeats
    gap = 16
    left = 335
    width = int(left + widths.sum() + gap * len(ids) + 340)
    step = 165
    height = 350 + step * len(genes) + 135
    f = plt.figure(figsize=(width / 240, height / 240), dpi=240)

    def label(x, ypos, text, size=12, align="center", color=ink, weight="normal"):
        f.text(
            x / width,
            1 - ypos / height,
            text,
            size=size,
            ha=align,
            va="center",
            color=color,
            weight=weight,
        )

    label(
        54,
        65,
        f"{title}    /    Single-cell expression    •    {len(df):,} cells",
        21,
        "left",
        weight="bold",
    )
    label(
        54,
        151,
        "All tracks share a 0–7 scale in log1p counts per 10,000 UMIs. Cells keep the same position across genes within each cluster.",
        12,
        "left",
    )
    label(left - 40, 237, "Cluster", 12, "right", weight="bold")
    label(left - 40, 298, "Cells", 11, "right")
    label(width - 164, 237, "Detected", 12, weight="bold")
    label(width - 164, 298, "Cells", 11)
    for k, g in enumerate(genes):
        mid = 350 + (k + 0.5) * step
        label(left - 40, mid, g, 13, "right", weight="bold")
        label(width - 164, mid, f"{y[g].gt(0).sum():,}", 12)
    x = left
    for i, cl in enumerate(ids):
        part = y.loc[df[method].eq(int(cl))].to_numpy()
        assert len(part) == sizes[i]
        np.testing.assert_allclose(part.mean(0), means[i], atol=1e-7)
        np.testing.assert_allclose((part > 0).mean(0) * 100, pct[i], atol=1e-6)
        values = np.repeat(rng.permutation(part, axis=0).T, repeats[i], axis=1)
        color = np.array(mpl.colormaps["tab20"]((int(cl) * 7) % 20)[:3])
        if color.mean() > 0.6:
            color *= 0.78
        w = int(widths[i])
        label(x + w / 2, 237, cl, 14, weight="bold")
        label(x + w / 2, 298, f"{sizes[i]:,}", 11)
        block = np.full((len(genes) * step, w, 3), 255, dtype=np.uint8)
        for k, row in enumerate(values):
            track = block[k * step : (k + 1) * step]
            h = step - 18
            track[8 : 8 + h] = [245, 248, 250]
            track[8 : 8 + h][np.arange(h, 0, -1)[:, None] <= np.rint(row * h / 7)] = (
                np.rint(color * 255).astype(np.uint8)
            )
            track[8 + h : 10 + h] = [197, 210, 219]
        f.figimage(block, xo=x, yo=135, origin="upper")
        x += w + gap
    label(
        54,
        height - 65,
        "Cell order is randomized within clusters (seed 0). Small clusters are widened for readability. Cell counts appear below cluster IDs.",
        11,
        "left",
    )
    f.savefig(O / f"{method}_tracks.png", dpi=240)
    plt.close(f)


def panel(tag, method, title):
    def pooled(table):
        return table[
            (table["set"] == tag)
            & (table.method == method)
            & (table.group == "all")
            & table.cluster.str.isdigit()
        ]

    j = pooled(joint).set_index("cluster")
    ids = sorted(j.index, key=int)
    d = pooled(src)

    def get(col):
        return (
            d.pivot(index="cluster", columns="gene", values=col).loc[ids, genes].values
        )

    a, b, diffs = get("mean"), get("pct"), get("rest_delta")
    sizes = j.loc[ids, "n"].to_numpy()
    assert sizes.sum() == (4087 if tag == "current" else 3006)
    assert np.isfinite(diffs).all()
    tracks(method, title, ids, sizes, a, b)
    heights = len(ids)
    f = plt.figure(figsize=(15.5, heights * 0.50 + 3.25))
    h = f.get_figheight()
    ax = f.add_axes([0.149, 1.48 / h, 0.786, (h - 3.2) / h])
    f.text(
        0.025,
        1 - 0.32 / h,
        title + "    /    Expression by cluster",
        weight="bold",
        size=20,
        va="top",
    )
    f.text(
        0.025,
        1 - 0.82 / h,
        "Each row pools all cells in one cluster. Hits count cells with high Apoe, high Tyrobp and low Trem2.",
        size=12,
        color="#465f76",
        va="top",
    )
    for line, left, right, name in [
        (0, 0, 2, "Apoe / Tyrobp / Trem2"),
        (0, 3, 5, "DAM"),
        (0, 6, 8, "Complement"),
        (0, 9, 12, "Homeostatic"),
    ]:
        ax.text(
            (left + right) / 2,
            -0.92,
            name,
            ha="center",
            weight="bold",
            size=12,
            clip_on=False,
        )
        ax.plot(
            [left - 0.42, right + 0.42], [-0.69, -0.69], color="#9db2c2", clip_on=False
        )
    ax.text(
        -1.23,
        -0.92,
        "Cluster (n)",
        ha="center",
        size=11,
        weight="bold",
        clip_on=False,
    )
    ax.text(
        13.28, -0.92, "Hits   (%)", ha="center", size=11, weight="bold", clip_on=False
    )
    for i, cl in enumerate(ids):
        n = sizes[i]
        num = j.at[cl, "strict"]
        ax.axhspan(i - 0.5, i + 0.5, color="#f2f6f8" if i % 2 == 0 else "white", lw=0)
        ax.text(
            -1.23,
            i,
            f"{cl}   ({n:,})",
            ha="center",
            va="center",
            weight="bold",
            size=11,
        )
        ax.text(
            13.28,
            i,
            f"{num}   ({100 * num / n:.2f})",
            ha="center",
            va="center",
            fontsize=10,
        )
        delta = diffs[i]
        rows.append(
            {
                "set": tag,
                "method": method,
                "cluster": cl,
                "n": n,
                "n_rest": sizes.sum() - n,
                "all_three_directions": bool(
                    delta[0] > 0 and delta[1] > 0 and delta[2] < 0
                ),
                **dict(zip(genes, delta)),
            }
        )
    yy, xx = np.indices(a.shape)
    ax.scatter(
        xx,
        yy,
        s=b * 2.52,
        c=a / np.maximum(a.max(0), 1e-10),
        cmap=tone,
        vmin=0,
        vmax=1,
        lw=0.3,
        ec="#386581",
    )
    for x in [2.5, 5.5, 8.5]:
        ax.axvline(x, color="#c3cfd9", lw=0.9)
    ax.set(
        xticks=range(13),
        xticklabels=genes,
        yticks=[],
        xlim=(-0.5, 12.5),
        ylim=(heights - 0.5, -0.5),
    )
    ax.tick_params(axis="x", pad=7)
    for spine in ax.spines.values():
        spine.set_visible(False)
    key = f.add_axes([0.11, 0.11 / h, 0.37, 0.75 / h])
    key.axis("off")
    key.set(xlim=(0, 1), ylim=(0, 1))
    key.text(0, 0.8, "Detected cells", weight="bold", size=10.5)
    for i, p in enumerate([0.01, 0.10, 0.25, 0.50, 1]):
        key.scatter(0.04 + 0.185 * i, 0.36, s=p * 252, c=cool, lw=0.3, ec=ink)
        key.text(0.075 + 0.185 * i, 0.36, f"{p:.0%}", va="center", size=10)
    f.text(
        0.56,
        0.7 / h,
        "Mean log1p per 10k / maximum for each gene",
        weight="bold",
        size=10.5,
    )
    f.colorbar(
        mpl.cm.ScalarMappable(cmap=tone),
        cax=f.add_axes([0.56, 0.41 / h, 0.31, 0.14 / h]),
        orientation="horizontal",
        ticks=[0, 0.25, 0.5, 0.75, 1],
    )
    f.savefig(O / f"{method}_dot.png", dpi=150, bbox_inches="tight", pad_inches=0.24)
    plt.close(f)

    a = diffs
    limit = np.ceil(np.abs(a).max() * 2) / 2
    f, ax = plt.subplots(figsize=(14, heights * 0.48 + 2.45))
    f.subplots_adjust(
        left=0.155,
        right=0.985,
        top=1 - 1.14 / f.get_figheight(),
        bottom=1.15 / f.get_figheight(),
    )
    f.text(
        0.03,
        1 - 0.23 / f.get_figheight(),
        title + "    /    Cluster mean minus mean of all other cells",
        va="top",
        weight="bold",
        size=18,
    )
    ax.imshow(a, cmap=diff, vmin=-limit, vmax=limit, aspect="auto")
    ax.set_xticks(range(13), genes)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(ids)), [f"{c}    ({n:,})" for c, n in zip(ids, sizes)])
    for x in [2.5, 5.5, 8.5]:
        ax.axvline(x, color="#b8cbd5")
    for (i, k), value in np.ndenumerate(a):
        ax.text(
            k,
            i,
            "0.00" if abs(value) < 0.005 else f"{value:+.2f}",
            ha="center",
            va="center",
            size=10.5,
            color="white" if abs(value) > 0.64 * limit else ink,
        )
    for spine in ax.spines.values():
        spine.set_visible(False)
    f.text(
        0.032,
        0.51 / f.get_figheight(),
        "Cluster (cells)     •     Difference in mean log1p per 10k",
        fontsize=11,
    )
    f.colorbar(
        mpl.cm.ScalarMappable(cmap=diff, norm=mpl.colors.Normalize(-limit, limit)),
        cax=f.add_axes(
            [0.65, 0.57 / f.get_figheight(), 0.29, 0.17 / f.get_figheight()]
        ),
        orientation="horizontal",
        ticks=np.linspace(-limit, limit, 5),
    )
    f.savefig(
        O / f"{method}_vs_rest.png", dpi=145, bbox_inches="tight", pad_inches=0.24
    )
    plt.close(f)


if __name__ == "__main__":
    for method, name in [
        ("scvi", "scVI"),
        ("pca", "PCA"),
        ("old", "June labels in GSE208629"),
    ]:
        panel("june" if method == "old" else "current", method, name)
    data = pd.DataFrame(rows)
    data.to_csv(O / "cluster_vs_rest.csv", index=False, float_format="%.8g")
    print(data.groupby("method").all_three_directions.sum())
