"""Create relative GitHub links to each analysis and its figures."""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "outputs"


def links(items):
    return " ・ ".join(f"[{title}]({path})" for title, path in items)


def create():
    with (ROOT / "tables/analysis.csv").open() as f:
        studies = list(csv.DictReader(f))
    rows = [
        "# 第2段階の図と集計表",
        "",
        "[第5号の図の見方](../../reports/20261216/05_reclustering.md) ｜ [第6号の安定性](../../reports/20261216/06_stability.md)",
        "",
        "all11は11研究、count10はTPMを除いた10研究、count9はさらにGSE295514を除いた9研究である。harmonyはPCA＋Harmonyを示す。",
        "",
    ]
    for item in studies:
        t = item["analysis"]
        rows.extend([f"## {t}　{item['cells']}細胞・核　{item['clusters']}クラスタ", ""])
        plots = {
            "UMAP": "map",
            "細胞構成": "composition",
            "安定性": "stability",
            "上位30 HVG": "hvg30",
            "上位15マーカー": "top15",
        }
        rows.extend(
            [links((label, f"figures/{t}_{suffix}.png") for label, suffix in plots.items()), ""]
        )
        panels = {
            "第1段階のdotplot": "dot_first",
            "第1段階のtracksplot": "tracks_first",
            "状態のdotplot": "dot_states",
            "状態のtracksplot": "tracks_states",
            "他系統": "dot_lineages",
        }
        rows.extend(
            [links((label, f"figures/{t}_{suffix}.png") for label, suffix in panels.items()), ""]
        )
        files = {
            "構成と頻度": "composition",
            "45条件": "stability",
            "全試行": "trials",
            "マーカー順位の一致": "agreement",
            "発現特性": "profiles",
            "上位100": "top100",
        }
        rows.extend(
            [links((label, f"tables/{prefix}_{t}.csv") for label, prefix in files.items()), ""]
        )
        rows.extend(
            [
                links(
                    [
                        ("GSE208629内の上位100", f"tables/top100_{t}_within.csv"),
                        ("遺伝子別平均", f"tables/{t}_means.csv"),
                        ("検出率", f"tables/{t}_detection.csv"),
                        ("旧IDの追跡", f"tables/history_{t}.csv"),
                        ("旧IDの図", f"figures/trace_{t}.png"),
                        ("第1段階との交差表", f"tables/{t}_by_cluster.csv"),
                    ]
                ),
                "",
            ]
        )
        for name, key in [("研究", "gse"), ("検体", "sample_id"), ("疾患・介入", "group")]:
            rows.extend(
                [
                    name
                    + "別　"
                    + links(
                        [
                            (what, f"tables/{t}_{file}_{key}.csv")
                            for what, file in [
                                ("細胞数", "by"),
                                ("クラスタ内の構成比", "fraction"),
                                ("各群内の割合", "within"),
                            ]
                        ]
                    ),
                    "",
                ]
            )
    rows.extend(["## 手法間で共通する細胞数", ""])
    for path in sorted((ROOT / "figures").glob("cross*.png")):
        name = path.stem[6:]
        pair = "all11_pca_all11_harmony" if name == "all11" else name
        rows.extend(
            [links([(pair, f"figures/{path.name}"), ("交差表", f"tables/cross_{pair}.csv")]), ""]
        )
    (ROOT / "README.md").write_text("\n".join(rows).rstrip() + "\n")


if __name__ == "__main__":
    create()
