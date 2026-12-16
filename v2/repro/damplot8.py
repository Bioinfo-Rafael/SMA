"""Paired expression dot plots and signed within-cluster contrasts for report 8."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from dam8 import O, genes
from matplotlib.colors import LinearSegmentedColormap

src = pd.read_csv(O / "genes.csv")
joint = pd.read_csv(O / "joint.csv")
ink = "#16354a"
cool = "#067774"
warm = "#bd4826"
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


def panel(tag, method, title):
    group = src[
        (src["set"] == tag)
        & src.gene.isin(genes)
        & src.group.isin(["Con", "SMA"])
        & src.method.isin([method, "overall"])
    ].copy()
    ids = ["all"] + sorted([k for k in group.cluster.unique() if k.isdigit()], key=int)
    d = group.set_index(["cluster", "group", "gene"])

    def get(col, origin):
        return d[col].unstack("gene").xs(origin, level="group").loc[ids, genes].values

    m1, m0 = get("mean", "SMA"), get("mean", "Con")
    n1, n0 = get("n", "SMA")[:, 0], get("n", "Con")[:, 0]
    p1, p0 = get("pct", "SMA"), get("pct", "Con")
    j = joint[(joint["set"] == tag) & joint.method.isin([method, "overall"])].set_index(
        ["cluster", "group"]
    )
    heights = len(ids)
    f = plt.figure(figsize=(15.5, heights * 0.72 + 3.25))
    h = f.get_figheight()
    ax = f.add_axes([0.149, 1.48 / h, 0.786, (h - 3.2) / h])
    f.text(
        0.025,
        1 - 0.32 / h,
        title + "    /    SMA and control",
        weight="bold",
        size=20,
        va="top",
    )
    f.text(
        0.025,
        1 - 0.82 / h,
        "Within each pair, SMA is above control. Numbers at right count cells meeting all three relative thresholds.",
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
        -1.1,
        -0.92,
        "ID    /    group (n)",
        ha="center",
        size=11,
        weight="bold",
        clip_on=False,
    )
    ax.text(
        13.28, -0.92, "Hits   (%)", ha="center", size=11, weight="bold", clip_on=False
    )
    for i, cl in enumerate(ids):
        ax.axhspan(
            2 * i - 0.5,
            2 * i + 1.5,
            color="#e6eef3" if i == 0 else ("#f2f6f8" if i % 2 == 0 else "white"),
            lw=0,
        )
        ax.text(
            -2.15,
            2 * i + 0.5,
            cl.upper(),
            ha="center",
            va="center",
            weight="bold",
            size=12,
        )
        for offset, (g, n) in enumerate([("SMA", n1[i]), ("Con", n0[i])]):
            num = j.at[(cl, g), "strict"]
            ax.text(
                -0.63,
                i * 2 + offset,
                f"{g}  ({n:,})",
                color=warm if offset == 0 else cool,
                ha="right",
                va="center",
                fontsize=10.7,
            )
            ax.text(
                12.61,
                i * 2 + offset,
                f"{num}   ({100 * num / n:.2f})",
                color=warm if offset == 0 else cool,
                va="center",
                fontsize=10,
            )
        delta = m1[i] - m0[i]
        rows.append(
            {
                "set": tag,
                "method": method,
                "cluster": cl,
                "sma_n": n1[i],
                "con_n": n0[i],
                "all_three_directions": bool(
                    delta[0] > 0 and delta[1] > 0 and delta[2] < 0
                ),
                **dict(zip(genes, delta)),
            }
        )
    a = np.stack([m1, m0], axis=1).reshape(-1, 13)
    b = np.stack([p1, p0], axis=1).reshape(-1, 13)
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
        ylim=(2 * heights - 0.5, -0.5),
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
    f.savefig(O / f"{method}_paired.png", dpi=150, bbox_inches="tight", pad_inches=0.24)
    plt.close(f)

    a = m1 - m0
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
        title + "    /    SMA minus control",
        va="top",
        weight="bold",
        size=18,
    )
    ax.imshow(a, cmap=diff, vmin=-0.7, vmax=0.7, aspect="auto")
    ax.set_xticks(range(13), genes)
    ax.xaxis.tick_top()
    ax.set_yticks(
        range(len(ids)), [f"{c.upper()}    ({s} / {t})" for c, s, t in zip(ids, n1, n0)]
    )
    ax.axhline(0.5, color="#8099a9", lw=1.5)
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
            color="white" if abs(value) > 0.47 else ink,
        )
    for spine in ax.spines.values():
        spine.set_visible(False)
    f.text(
        0.032,
        0.51 / f.get_figheight(),
        "Cluster (SMA / control cells)     •     Difference in mean log1p per 10k",
        fontsize=11,
    )
    f.colorbar(
        mpl.cm.ScalarMappable(cmap=diff, norm=mpl.colors.Normalize(-0.7, 0.7)),
        cax=f.add_axes(
            [0.65, 0.57 / f.get_figheight(), 0.29, 0.17 / f.get_figheight()]
        ),
        orientation="horizontal",
        extend="both",
        ticks=[-0.7, -0.35, 0, 0.35, 0.7],
    )
    f.savefig(O / f"{method}_delta.png", dpi=145, bbox_inches="tight", pad_inches=0.24)
    plt.close(f)


if __name__ == "__main__":
    for method, name in [
        ("scvi", "scVI"),
        ("pca", "PCA"),
        ("old", "June labels in GSE208629"),
    ]:
        panel("june" if method == "old" else "current", method, name)
    data = pd.DataFrame(rows)
    data.to_csv(O / "delta.csv", index=False, float_format="%.7g")
    print(data.groupby("method").all_three_directions.sum())
