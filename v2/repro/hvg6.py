"""One page per 40 stage-2 HVGs, including all genes in dispersion order."""

from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
from reportlab.lib.colors import HexColor, Color
from atlas6 import (
    T,
    F,
    V,
    hv,
    rank,
    blocks,
    dots,
    tracks,
    color,
    cmap,
    ink,
    accent,
    muted,
)
from PIL import Image
import numpy as np
import pandas as pd


def atlas(stage):
    c = canvas.Canvas(
        str(F / (stage + "_hvg_all.pdf")),
        pagesize=(1440, 1030),
        pageCompression=1,
        invariant=1,
    )
    method = "scVI" if stage == "scvi" else "PCA"
    c.setTitle(method + " + Leiden | 2,000 HVGs | GSE208629")

    def text(x, y, s, size=10, shade=ink, bold=False, align="left"):
        c.setFillColor(HexColor(shade))
        c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
        {"left": c.drawString, "right": c.drawRightString, "mid": c.drawCentredString}[
            align
        ](x, y, str(s))

    groups = blocks(stage)
    colors = [color(stage, i) for i in range(len(groups))]
    for page in range(50):
        start = page * 40
        genes = rank[start : start + 40]
        x = hv[genes].values
        avg, pct = dots(x, groups)
        maxm = avg.max(1)
        maxx = x.max(0)
        text(
            34,
            996,
            "02    /    " + method + " + Leiden     /     4,477 cells",
            13,
            accent,
            True,
        )
        text(
            1404,
            996,
            f"GSE208629      /      {page + 1:02d} of 50",
            12,
            muted,
            align="right",
        )
        text(
            34,
            961,
            f"Highly variable genes     /     ranks {start + 1:,} – {start + 40:,}",
            22,
            bold=True,
        )
        text(
            34,
            938,
            "Ranked by normalized dispersion on the retained cells. Expression units are log1p counts per 10,000 UMIs. Numbers above columns are cluster IDs.",
            12,
            muted,
        )
        text(186, 910, "Dot plot", 14, bold=True)
        text(754, 910, "Tracks plot", 14, bold=True)
        text(34, 880, "Rank", 10, muted)
        text(78, 880, "Gene", 10, muted)
        text(722, 880, "Max mean", 10, muted, align="right")
        text(1402, 880, "Max cell", 10, muted, align="right")
        c.drawImage(
            ImageReader(Image.fromarray(tracks(x, groups, colors, 34, 145))),
            754,
            70,
            585,
            800,
        )
        for j, cl in enumerate(colors):
            for left, w in [(186, 480), (754, 585)]:
                xx = left + (j + 0.5) * w / len(groups)
                text(xx, 880, j, 11, ink, True, "mid")
                c.setFillColor(HexColor(cl))
                c.rect(
                    xx - w / len(groups) * 0.46,
                    871,
                    w / len(groups) * 0.92,
                    3,
                    stroke=0,
                    fill=1,
                )
        for i, gene in enumerate(genes):
            yy = 860 - 20 * i
            if i % 2 == 0:
                c.setFillColor(HexColor("#edf3f6"))
                c.rect(28, yy - 10, 701, 20, stroke=0, fill=1)
            text(34, yy - 4, start + i + 1, 10, muted)
            text(78, yy - 4, gene, min(11, 180 / len(gene)), bold=True)
            text(722, yy - 4, f"{maxm[i]:.3f}", 10, muted, align="right")
            text(1402, yy - 4, f"{maxx[i]:.2f}", 10, muted, align="right")
            for j in range(len(groups)):
                if pct[i, j] <= 0:
                    continue
                c.setFillColor(Color(*cmap(avg[i, j] / max(maxm[i], 1e-10))[:3]))
                c.setStrokeColor(HexColor("#49878a"))
                c.setLineWidth(0.32)
                c.circle(
                    186 + (j + 0.5) * 480 / len(groups),
                    yy,
                    8 * np.sqrt(pct[i, j]),
                    fill=1,
                    stroke=1,
                )
        text(
            34,
            42,
            "Area = fraction detected. Color = mean / max mean per gene.",
            11,
            muted,
        )
        text(
            754,
            42,
            "Each cluster has the same width. Bar height = expression / max cell per gene.",
            11,
            muted,
        )
        text(
            754,
            23,
            "Cells in input order. When a pixel covers multiple cells it shows the peak.",
            10,
            muted,
        )
        for j, val in enumerate([0.1, 0.25, 0.5, 1]):
            c.setFillColor(HexColor(accent))
            c.circle(46 + j * 80, 23, 8 * np.sqrt(val), fill=1, stroke=0)
            text(62 + j * 80, 20, f"{val:.0%}")
        for i in range(100):
            c.setFillColor(Color(*cmap(i / 99)[:3]))
            c.rect(435 + i * 2, 18, 2.1, 9, stroke=0, fill=1)
        text(420, 19, "0")
        text(644, 19, "1")
        c.showPage()
    c.save()


if __name__ == "__main__":
    df = pd.read_csv(V / "hvg_rank.csv")
    df["rank"] = np.arange(1, len(df) + 1)
    df["page"] = (df["rank"] - 1) // 40 + 1
    df.to_csv(T / "hvg_index.csv", index=False)
    for stage in ("pca", "scvi"):
        atlas(stage)
