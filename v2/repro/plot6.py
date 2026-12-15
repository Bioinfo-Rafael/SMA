from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

T = Path(__file__).resolve().parent / "tables/first6"
for method in ["scvi", "pca"]:
    s = pd.read_csv(T / "state.csv").query("method==@method")
    c = (
        pd.read_csv(T / "clusters.csv")
        .query("method==@method")
        .sort_values("fold", ascending=False)
        .set_index("cluster")
    )
    cols = ["homeostatic", "DAM", "complement", "Dusp1", "Lgals1"]
    vals = [
        s[s.group == g].set_index("cluster").reindex(c.index)[cols]
        for g in ["all", "SMA", "Con"]
    ]
    delta = vals[1] - vals[2]
    fig, (a, b, d) = plt.subplots(
        1,
        3,
        figsize=(13, 8.4),
        gridspec_kw={"width_ratios": [1, 1.6, 1.6], "wspace": 0.14},
    )
    row = np.arange(len(c))
    for shift, label, color, key in [
        (-0.17, "SMA", "#ba481f", "sma_rate"),
        (0.17, "Control", "#126595", "con_rate"),
    ]:
        a.barh(row + shift, 100 * c[key], height=0.31, label=label, color=color)
    a.set_yticks(row, [f"{i}   ({n})" for i, n in zip(c.index, c.n)])
    a.set_ylim(len(c) - 0.5, -0.5)
    a.spines[["right", "top", "left"]].set_visible(False)
    a.set_xlabel("Share within sample (%)")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, frameon=False)
    a.set_title("Cluster (cells)", pad=14)
    for ax, m, title in [
        (b, vals[0], "Mean across cells"),
        (d, delta, "SMA minus control"),
    ]:
        z = (m - m.mean()) / m.std() if ax == b else m
        ax.imshow(
            z,
            cmap="RdBu_r",
            vmin=-2 if ax == b else -0.8,
            vmax=2 if ax == b else 0.8,
            aspect="auto",
            alpha=0.65,
        )
        for i, line in enumerate(m.values):
            for j, v in enumerate(line):
                ax.text(
                    j,
                    i,
                    "NA" if np.isnan(v) else f"{v:.2f}",
                    ha="center",
                    va="center",
                    fontsize=9,
                )
        ax.set_xticks(range(5), ["Homeo.", "DAM", "C1q", "Dusp1", "Lgals1"])
        ax.set_yticks([])
        ax.set_title(title, pad=14)
        ax.spines[:].set_visible(False)
    fig.suptitle(
        ("scVI" if method == "scvi" else "PCA") + "  |  GSE208629  •  4,477 cells",
        fontsize=16,
        y=0.98,
    )
    fig.text(
        0.405,
        0.042,
        "First three columns: gene set scores. Last two: log1p expression.\nCenter colors: within-column z scores. Right colors: raw differences. NA: missing group.",
        fontsize=9,
    )
    fig.savefig(T / (method + ".png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
