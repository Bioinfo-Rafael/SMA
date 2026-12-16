"""Plot the two SMA pools and the three-gene rule from the published tables."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parent / "outputs"
SMA = "#b63452"
CON = "#176f87"
INK = "#183547"


def paired(ax, rows, labels, limit):
    y = np.arange(len(rows))
    for i, (s, c) in enumerate(rows):
        ax.plot([s, c], [i, i], color="#adbfc8", zorder=1, lw=1.6)
        ax.text(-0.005, i, f"{s:.2%}    {c:.2%}", ha="right", va="center", fontsize=9, color=INK)
    for pos, values, color in [
        ("SMA", [r[0] for r in rows], SMA),
        ("Littermate", [r[1] for r in rows], CON),
    ]:
        ax.scatter(
            values, y, c=color, s=51, label=pos, edgecolors="white", linewidth=0.8, zorder=3
        )
    ax.set_yticks(y, labels, ha="right", color=INK)
    ax.tick_params(axis="y", pad=105, length=0)
    ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.grid(axis="x", lw=0.6, color="#dfe6e9")
    ax.set_axisbelow(True)
    ax.set_ylim(len(rows) - 0.4, -0.8)
    ax.set_xlim(0, limit)
    ax.text(-0.005, -0.67, "SMA     Littermate", ha="right", color=INK, fontsize=9, weight="bold")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.legend(loc="upper right", frameon=False, ncol=2, fontsize=9)


def main():
    rows, labels = [], []
    for scope in ["all11", "count10", "count9"]:
        for method in ["harmony"] if scope == "all11" else ["harmony", "scvi"]:
            data = pd.read_csv(ROOT / "tables" / f"stability_{scope}_{method}.csv")
            for entry in data[data.priority].itertuples():
                technique = "Harmony" if method == "harmony" else "scVI"
                studies = scope.replace("all", "").replace("count", "")
                labels.append(f"{studies} studies   /   {technique} {entry.cluster}")
                rows.append((entry.SMA_fraction, entry.Con_fraction))
    fig, axes = plt.subplots(2, 1, figsize=(10.8, 8.7))
    fig.subplots_adjust(left=0.43, right=0.96, top=0.86, bottom=0.09, hspace=0.56)
    paired(axes[0], rows, labels, 0.12)
    f = pd.read_csv(ROOT / "tables/frequencies.csv")
    combos = [
        ("noncycling", "triple", "Each gene ≥ 1 UMI"),
        ("noncycling", "high", "Each gene ≥ 2 UMI"),
        ("noncycling", "triple_home", "≥ 1 UMI + homeostatic"),
        ("noncycling", "triple_lowDAM", "Above + 4 DAM genes undetected"),
        ("xist_pos", "triple", "≥ 1 UMI   /   Xist detected"),
        ("xist_neg", "triple", "≥ 1 UMI   /   Xist undetected"),
    ]
    pairs = []
    for sub, state, _ in combos:
        r = f[(f.adjust == "raw") & (f.subset == sub) & (f.state == state)].iloc[0]
        pairs.append((r.SMA, r.Con))
    paired(axes[1], pairs, [c[2] for c in combos], 0.18)
    fig.text(
        0.035,
        0.947,
        "SMA and littermate pools   /   GSE208629",
        weight="bold",
        fontsize=19,
        color=INK,
    )
    fig.text(
        0.035,
        0.901,
        "A    Cluster frequency among all stage 2 candidates   ·   2,477 SMA and 1,810 littermate cells",
        weight="bold",
        color=INK,
        fontsize=11,
    )
    fig.text(
        0.035,
        0.455,
        "B    C5ar1 + Cxcl2 + Il1b among noncycling resident candidates   ·   1,892 SMA and 1,309 littermate cells",
        weight="bold",
        color=INK,
        fontsize=11,
    )
    fig.text(
        0.035,
        0.02,
        "One pool per group. The last two rows use stratum-specific denominators. Markers in the same row may overlap.",
        fontsize=9,
        color=INK,
    )
    fig.savefig(ROOT / "figures/pools.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
