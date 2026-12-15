import pandas as pd
import numpy as np
from pathlib import Path
from shutil import copyfile

H = Path(__file__).resolve().parent
O = H.parent / "results/repro"
D = O / "first6"
T = H / "tables/first6"
T.mkdir(exist_ok=True)
for f in (D / "tables").iterdir():
    if f.is_file():
        copyfile(f, T / f.name)


def load(name):
    return pd.read_csv(D / (name + ".csv.gz"), index_col="uid")


def save(df, name):
    df.to_csv(T / (name + ".csv"), index=False, float_format="%.6g")


f = load("first_labels")
a = pd.read_csv(O / "audit.csv.gz", index_col="uid").loc[f.index]
assert len(f) == 27397 and a.qc.all() and a.predicted_doublet.eq(False).all()
old = (O / "trace98/ids.txt").read_text().splitlines()
c = pd.read_csv(O / "alternatives/candidate211.csv").uid
a["old"] = a.index.isin(old)
a["target"] = a.index.isin(c)
a["sma"] = a.group.eq("SMA")
p = pd.read_csv(T / "first.csv")
flags = {}
stats = []
for run in f:
    sub = p[p.run == run]
    flags[run] = f[run].isin(sub[sub.selected].cluster)
    i = flags[run]
    j = flags["r3s0"]
    stats.append(
        dict(
            run=run,
            n_clusters=len(sub),
            chosen=sub.selected.sum(),
            n=i.sum(),
            jaccard=(i & j).sum() / (i | j).sum(),
            sma=a.sma[i].sum(),
            old=a.old[i].sum(),
            target=a.target[i].sum(),
        )
    )
save(pd.DataFrame(stats), "selection")
base = flags["r3s0"]
grouped = a.groupby(f.r3s0)
q = grouped[["old", "target", "sma", "singlet", "core"]].sum()
q.index.name = "cluster"
save(p[p.run == "r3s0"].join(q, on="cluster"), "initial")
x = load("second_labels")
assert set(x.index) == set(a.index[base]) and len(x.columns) == 26
s = load("state").loc[x.index]
a = a.loc[x.index]
a["cycle"] = s.iloc[:, -6:].gt(0).sum(axis=1) >= 2
a["source"] = f.loc[x.index, "r3s0"]
assert s.notna().all().all()


def numbers(mask):
    sm = a.sma[mask].sum()
    co = mask.sum() - sm
    sr = sm / a.sma.sum()
    cr = co / (~a.sma).sum()
    return dict(
        n=sm + co,
        sma=sm,
        con=co,
        sma_rate=sr,
        con_rate=cr,
        fold=sr / cr if cr else np.inf,
        old=a.old[mask].sum(),
        target=a.target[mask].sum(),
        cycle=a.cycle[mask].sum(),
        median_umi=a.total_counts[mask].median(),
    )


out = []
trials = []
rows = []
for method in ["pca", "scvi"]:
    ref = method + "_0_15_1"
    for k in sorted(x[ref].unique()):
        mask = x[ref] == k
        label = dict(method=method, cluster=k)
        for group, sel in [
            ("all", mask),
            ("SMA", mask & a.sma),
            ("Con", mask & ~a.sma),
        ]:
            if sel.any():
                rows.append(
                    dict(
                        **label,
                        group=group,
                        n=sel.sum(),
                        **s[sel].mean(),
                        **{
                            "pct_" + g: v
                            for g, v in s[sel].iloc[:, 4:].gt(0).mean().items()
                        },
                    )
                )
        test = []
        for col in x:
            if col == ref:
                continue
            if col.split("_")[0] != method and not col.endswith("_0_15_1"):
                continue
            kind = (
                "cross"
                if not col.startswith(method)
                else ("seed" if col.split("_")[1] != "0" else "grid")
            )
            counts = x.loc[mask, col].value_counts()
            jac = counts / (mask.sum() + x[col].value_counts() - counts)
            best = jac.idxmax()
            test.append(
                dict(
                    **label,
                    run=col,
                    kind=kind,
                    best=best,
                    j=jac.max(),
                    **numbers(x[col] == best),
                )
            )
        trials += test
        row = dict(**label, **numbers(mask))
        for kind, z in pd.DataFrame(test).groupby("kind"):
            row[kind + "_j"] = z.j.median()
            row[kind + "_up"] = (z.fold > 1).mean()
            row[kind + "_only"] = (z.con == 0).sum()
        row["pass_screen"] = (
            row["n"] >= 30
            and row["fold"] >= 1.5
            and min(row["seed_j"], row["grid_j"]) >= 0.60
            and min(row["seed_up"], row["grid_up"]) >= 0.8
        )
        out.append(row)
save(pd.DataFrame(out), "clusters")
save(pd.DataFrame(rows), "state")
save(pd.DataFrame(trials), "trials")
a[["group", "source", "old", "target", "cycle", "singlet", "core"]].join(
    x[["pca_0_15_1", "scvi_0_15_1"]]
).to_csv(T / "selected.csv", index_label="uid")
print(pd.DataFrame(stats))
print(
    pd.DataFrame(out)[
        [
            "method",
            "cluster",
            "n",
            "sma",
            "con",
            "fold",
            "old",
            "target",
            "cycle",
            "seed_j",
            "grid_j",
            "cross_j",
            "pass_screen",
        ]
    ]
    .round(2)
    .to_string(index=False)
)
extra = []
for kind in ["sample", "depth"]:
    for seed in range(3):
        labs = load(kind + str(seed))
        assert labs.index.is_unique and labs.index.isin(x.index).all()
        assert len(labs) == (len(x) if kind == "depth" else int(0.8 * len(x)))
        for method in labs:
            ref = x.loc[labs.index, method + "_0_15_1"]
            groups = labs[method]
            for k in sorted(ref.unique()):
                inter = groups[ref == k].value_counts()
                jac = inter / ((ref == k).sum() + groups.value_counts() - inter)
                b = jac.idxmax()
                sel = groups == b
                sma = a.loc[labs.index, "sma"]
                sr = sel[sma].mean()
                cr = sel[~sma].mean()
                extra.append(
                    dict(
                        method=method,
                        cluster=k,
                        kind=kind,
                        seed=seed,
                        j=jac.max(),
                        best=b,
                        shared=inter[b],
                        n=sel.sum(),
                        sma=(sma & sel).sum(),
                        con=(~sma & sel).sum(),
                        fold=sr / cr if cr else np.inf,
                        up=sr > cr,
                    )
                )
extra = pd.DataFrame(extra)
save(extra, "stress")
z = (
    extra.groupby(["method", "cluster", "kind"])
    .agg(median_j=("j", "median"), up=("up", "sum"), median_fold=("fold", "median"))
    .reset_index()
)
save(z, "stress_summary")
print(z[z.cluster.isin([8, 11, 2, 3, 9, 12])].round(3))
assert (
    len(
        set((T / "first.genes").read_text().splitlines()).intersection(
            (T / "second.genes").read_text().splitlines()
        )
    )
    == 869
)
assert len(trials) == 34 * 13 and len(extra) == 34 * 6
for method in ["pca", "scvi"]:
    chk = pd.DataFrame(out).query("method==@method")
    assert chk.n.sum() == 4477 and chk.old.sum() == 93 and chk.target.sum() == 211
meta = a.join(x[["pca_0_15_1", "scvi_0_15_1"]])
for method in ["pca", "scvi"]:
    groups = meta.groupby([method + "_0_15_1", "group"])
    save(
        groups.agg(
            n=("old", "size"),
            umi=("total_counts", "median"),
            genes=("n_genes_by_counts", "median"),
            old=("old", "sum"),
            prior211=("target", "sum"),
            core=("core", "sum"),
            myeloid=("singlet", "sum"),
            cycle=("cycle", "sum"),
        ).reset_index(),
        method + "_qc",
    )
runs=[]
for file in ['second_labels']+[kind+str(i) for kind in ['depth','sample'] for i in range(3)]:
    assignments=load(file)
    for col,assignment in assignments.items():
        counts=pd.crosstab(assignment,a.loc[assignment.index,'group'])
        runs.append(dict(input=file,method=col,n=len(assignment),clusters=len(counts),sma_only=(counts.Con==0).sum(),control_only=(counts.SMA==0).sum()))
assert len(runs)==38
save(pd.DataFrame(runs),'exclusive')
summary=pd.DataFrame(out).merge(z.pivot(index=['method','cluster'],columns='kind',values='median_j').reset_index(),on=['method','cluster'])
summary=summary.merge(z.pivot(index=['method','cluster'],columns='kind',values='up').add_suffix('_up').reset_index(),on=['method','cluster'])
summary['pass_all']=summary.pass_screen & (summary.depth>=.6)&(summary['sample']>=.6)&(summary.depth_up==3)&(summary.sample_up==3)
save(summary,'reproducibility')
