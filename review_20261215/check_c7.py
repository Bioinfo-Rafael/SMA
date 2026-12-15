"""Read-only audit of June 15 labels and GSE208629 raw UMI matrices.
Run from the project with v2/.venv/bin/python review_20261215/check_c7.py.
Rows labelled 'other' are all other cells in the saved microglia selection.
"""
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.io import mmread

OUT = Path(__file__).resolve().parent
V2 = OUT.parent / 'v2'
RAW = V2 / 'data/extracted/GSE208629'
GENES = ('Apoe Tyrobp Trem2 Dusp1 Lgals1 Gpnmb Cst7 Lpl Cd68 C1qa C1qb C1qc '
         'P2ry12 Tmem119 Cx3cr1 Sall1 Hexb Fcrls Csf1r Aif1 Siglech '
         'Lyve1 F13a1 Mrc1 Pf4 Cd163 Ms4a7 Ccr2 Ly6c2 S100a8 Lyz2 '
         'Ccl2 Ier3 Fos Jun Atf3 Hspa1a Mki67 Top2a').split()

with h5py.File(V2/'results/microglia_subclustering/adata_microglia_subclustered.h5ad') as f:
    def obs(name):
        col = f['obs'][name]
        if isinstance(col, h5py.Group):
            return pd.Categorical.from_codes(col['codes'][:], col['categories'].asstr()[:])
        return col.asstr()[:]
    df = pd.DataFrame({k: obs(k) for k in ['source_accession','Condition','cell_uid','microglia_leiden_r05']})
assert df.cell_uid.is_unique
df['c7'] = df.microglia_leiden_r05 == '7'
assert (len(df), df.c7.sum()) == (66850, 98), 'Expected the June 15 partition'
table = df.groupby(['source_accession','Condition'], observed=True).c7.agg(['sum','size'])
table['percent'] = 100*table['sum']/table['size']
table.to_csv(OUT/'composition.csv',float_format='%.5f')
rows = []
summary = []
co = []
for gsm, label, condition in [('GSM6355861','SMA','SMA'),('GSM6355862','Con','WT')]:
    def path(part):
        return RAW/f'{gsm}_{label}_{part}.gz'
    cells = df[(df.source_accession=='GSE208629') & (df.Condition==condition)]
    prefix = f'GSE208629__GSE208629_{label}_'
    assert cells.cell_uid.str.startswith(prefix).all()
    bc = pd.Index(pd.read_csv(path('barcodes.tsv'),header=None)[0])
    idx = bc.get_indexer(cells.cell_uid.str.removeprefix(prefix))
    assert (idx>=0).all() and len(set(idx))==len(idx)
    genes = pd.Index(pd.read_csv(path('features.tsv'),sep='\t',header=None)[1])
    mat = mmread(path('matrix.mtx'))
    assert mat.shape==(len(genes),len(bc))
    x = mat.tocsc()[:,idx].tocsr()
    del mat
    totals = x.sum(axis=0).A1
    assert (totals>0).all()
    panel = {g:x[genes==g,:].sum(axis=0).A1 for g in GENES if g in genes}
    print(gsm, len(cells), 'missing:',set(GENES)-set(panel))
    for group, mask in [('C7',cells.c7.values),('other',~cells.c7.values),('all',np.ones(len(cells),bool))]:
        summary.append([gsm,label,group,mask.sum(),np.median(totals[mask]),np.median(x[:,mask].getnnz(axis=0))])
        for markers in ['Mrc1 Lyve1 Ms4a7 Pf4','Mrc1 Lyve1 Pf4','P2ry12 Tmem119 Hexb']:
            n = np.logical_and.reduce([panel[g][mask]>0 for g in markers.split()]).sum()
            co.append([gsm,label,group,markers,mask.sum(),n,100*n/mask.sum()])
        for g, vals in panel.items():
            n = (vals[mask]>0).sum()
            rows.append([gsm,label,group,g,mask.sum(),n,100*n/mask.sum(),
                         np.log1p(1e4*vals[mask]/totals[mask]).mean()])
pd.DataFrame(summary,columns=['GSM','group','subset','cells','median_UMI','median_features']).to_csv(OUT/'qc.csv',index=False)
pd.DataFrame(co,columns=['GSM','group','subset','genes','cells','all_detected','percent']).to_csv(OUT/'codetection.csv',index=False,float_format='%.5f')
a = pd.DataFrame(rows,columns=['GSM','group','subset','gene','cells','detected','detected_pct','mean_log1p_CP10k'])
a.to_csv(OUT/'markers.csv',index=False,float_format='%.5f')
print(a.pivot(index='gene',columns=['group','subset'],values='detected_pct').round(1).to_string())
