"""Plot matched log-expression contrasts, never condition contrasts within clusters."""

from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

out = Path(__file__).resolve().parent / "tables/nine"
t = pd.read_csv(out / "targets.csv").set_index("target")
g = pd.read_csv(out / "profiles.csv").pivot(
    index="target", columns="gene", values="matched_delta"
)
ink = "#17334b"
cmap = LinearSegmentedColormap.from_list(
    "match", ["#145991", "#85c6db", "#fafaf7", "#fac68d", "#b63817"]
)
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


def draw(name, title, labels, panels, lines):
    ids = list(labels)
    genes = [gene for _, gs in panels for gene in gs.split()]
    a = g.loc[ids, genes].to_numpy()
    h = len(ids) * 0.56 + 3.6
    f = plt.figure(figsize=(17, h))
    f.text(0.026, 1 - 0.44 / h, title, size=19, weight="bold")
    f.text(
        0.026,
        1 - 0.82 / h,
        "Mean log1p per 10,000 UMIs minus matched reference    /    n = cells with five matches    /    Blue indicates lower expression, orange higher",
        size=12,
    )
    ax = f.add_axes([0.185, 1.02 / h, 0.796, (h - 3.12) / h])
    norm = mpl.colors.SymLogNorm(linthresh=0.2, vmin=-2.5, vmax=2.5)
    im = ax.imshow(a, aspect="auto", cmap=cmap, norm=norm)
    ax.set_xticks(range(len(genes)), genes)
    ax.xaxis.tick_top()
    ax.set_yticks(
        range(len(ids)), [f"{labels[k]}   ({int(t.at[k, 'matched'])})" for k in ids]
    )
    ax.tick_params(pad=8)
    for (i, j), v in np.ndenumerate(a):
        ax.text(
            j,
            i,
            f"{v:+.2f}" if abs(v) >= 0.005 else "0.00",
            ha="center",
            va="center",
            size=10.1,
            color="white" if abs(v) > 0.85 else ink,
        )
    x = 0
    for tag, gs in panels:
        end = x + len(gs.split())
        ax.text(
            (x + end - 1) / 2,
            -1.57,
            tag,
            ha="center",
            size=12,
            weight="bold",
            clip_on=False,
        )
        ax.plot(
            [x - 0.42, end - 0.58],
            [-1.34, -1.34],
            lw=1.8,
            color="#7f9dad",
            clip_on=False,
        )
        if x:
            ax.axvline(x - 0.5, lw=1.2, color="white")
        x = end
    for i in lines:
        ax.axhline(i - 0.5, lw=2, color=ink)
    ax.set_ylim(len(ids) - 0.5, -0.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    f.text(
        0.026,
        0.48 / h,
        "Same library, similar UMI count and mitochondrial fraction. Color scale is nonlinear beyond ±0.2.",
        size=10.8,
    )
    ticks = [-2, -1, -0.5, -0.2, 0, 0.2, 0.5, 1, 2]
    cb = f.colorbar(
        im,
        cax=f.add_axes([0.643, 0.58 / h, 0.323, 0.15 / h]),
        orientation="horizontal",
        ticks=ticks,
    )
    cb.ax.set_xticklabels([str(x) for x in ticks], size=10)
    cb.ax.minorticks_off()
    f.savefig(out / (name + ".png"), dpi=170)
    plt.close(f)


draw(
    "inflammation",
    "Inflammatory and DAM-associated genes across subsets of PCA 5",
    {
        "p5_s7": "PCA 5 ∩ scVI 7",
        "p5_s8": "PCA 5 ∩ scVI 8",
        "p5_s1": "PCA 5 ∩ scVI 1",
        "scvi7": "scVI 7",
        "pca5": "PCA 5",
        "scvi8": "scVI 8",
        "pca4": "PCA 4",
        "triple": "Three genes detected",
    },
    [
        ("Inflammatory response", "C5ar1 Cxcl2 Il1b Cd14 Nlrp3 Il1a Tnf"),
        ("DAM-associated", "Spp1 Axl Lpl Cst7 Cd9"),
        ("Homeostatic", "P2ry12 Tmem119 Cx3cr1 Sall1"),
    ],
    [3, 5, 7],
)
draw(
    "dam",
    "DAM, complement and homeostatic markers by cluster",
    {
        "scvi7": "scVI 7",
        "scvi1": "scVI 1",
        "scvi12": "scVI 12",
        "scvi8": "scVI 8",
        "pca5": "PCA 5",
        "pca8": "PCA 8",
        "pca4": "PCA 4",
        "scvi3": "scVI 3 (cycling)",
        "pca11": "PCA 11 (cycling)",
    },
    [
        ("DAM-associated", "Apoe Tyrobp Trem2 Gpnmb Cst7 Lpl"),
        ("Complement", "C1qa C1qb C1qc"),
        ("Homeostatic", "P2ry12 Tmem119 Cx3cr1 Sall1"),
        ("Additional", "Dusp1 Lgals1"),
    ],
    [4, 7],
)
