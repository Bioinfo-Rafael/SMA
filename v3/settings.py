"""Fixed inputs and coding decisions shared by the v3 pipeline."""

import json
import os
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "v2/data"
RUN = Path(os.environ.get("SMA_RUN", HERE / "results"))
TABLE = RUN / "tables"
FIG = RUN / "figures"
FULL = RUN / "full"
for folder in (TABLE, FIG, FULL):
    folder.mkdir(parents=True, exist_ok=True)

DESIGN = pd.read_csv(HERE / "sample_design.csv").fillna("unassigned")
STUDIES = sorted(DESIGN.source_accession.unique())
SMA = "GSE208629"
TPM = "GSE167331"
CORTEX = "GSE206330"
LARGE = "GSE295514"
NUCLEI = {"GSE173524", "GSE219201", "GSE242939"}
SPINAL = set(STUDIES) - NUCLEI - {"GSE178693", CORTEX, LARGE}
COUNTS = [s for s in STUDIES if s != TPM]
SCOPES = {"all11": STUDIES, "count10": COUNTS, "count9": [s for s in COUNTS if s != LARGE]}

MARKERS = pd.read_csv(HERE / "markers.csv")
PANELS = {r.panel: r.genes.upper().split() for r in MARKERS.itertuples()}
FIRST = list(MARKERS.loc[MARKERS.stage == 1, "panel"])
LINEAGES = {
    "Neuron": "Snap25 Syt1 Rbfox3",
    "Astrocyte": "Aqp4 Slc1a3 Aldoc",
    "Oligodendrocyte": "Plp1 Mbp Mog",
    "OPC": "Pdgfra Cspg4 Vcan",
    "Schwann": "Mpz Pmp22 Prx",
    "Endothelium": "Pecam1 Cldn5 Kdr",
    "Mural": "Rgs5 Pdgfrb Acta2",
    "Fibroblast": "Col1a1 Col1a2 Dcn",
    "Ependyma": "Foxj1 Ccdc153 Tmem212",
    "Erythroid": "Hba-a1 Hbb-bs Alas2",
    "Lymphoid": "Cd3d Cd79a Nkg7",
    "Granulocyte": "Mpo Elane Retnlg",
    "Monocyte": "Ccr2 Ly6c2 S100a9",
    "BAM": "Mrc1 Lyve1 Pf4 Cd163",
}
EXTRA = {
    "Interferon": "Isg15 Ifit3 Irf7 Ifitm3",
    "Development": "Spp1 Gpnmb Igf1 Clec7a",
    "WhiteMatter": "Lpl Cst7 Itgax Clec7a",
    "Sex": "Xist Ddx3y Kdm5d Uty",
}
PLOT_PANELS = {**PANELS, **{k: v.upper().split() for k, v in {**LINEAGES, **EXTRA}.items()}}
V6_CONFIG = HERE / "config.json"
if not V6_CONFIG.is_file():
    V6_CONFIG = HERE.parent / "v2/repro/config.json"
V6 = json.loads(V6_CONFIG.read_text())["panels"]
OTHER = "Smn1 Xist Ddx3y Eif2s3y Kdm5d Uty".upper().split()
EXCLUDE = set(OTHER).union(*(PANELS[k] for k in FIRST))
EXCLUDE.update(g.upper() for genes in V6.values() for g in genes)
GENES = sorted(EXCLUDE.union(*PLOT_PANELS.values()))
N_HVG = 2000
SEED = 0
K = 15
DIMS = 30
GRID = [(k, r, seed) for k in [10, 15, 20] for r in [0.7, 1.0, 1.3] for seed in range(5)]


def save(frame, name, index=True):
    frame.to_csv(TABLE / (name + ".csv"), index=index, float_format="%.7g")
