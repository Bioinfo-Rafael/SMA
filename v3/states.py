"""Post-selection analyses only. Reproduce report 9 rules and trace prior IDs."""

from itertools import combinations

import numpy as np
import pandas as pd
from audit_inputs import require
from settings import HERE, PANELS, RUN, SCOPES, TPM, save
from stability import match

TAGS = [
    f"{scope}_{method}"
    for scope in SCOPES
    for method in ["pca", "harmony", "scvi"]
    if not (scope == "all11" and method == "scvi")
]


def flags(x):
    def hits(text):
        g = text.upper().split()
        require(x[g].notna().all().all(), text)
        return x[g].gt(0).sum(axis=1)

    tri = "C5AR1 CXCL2 IL1B"
    resident = hits("P2ry12 Tmem119 Fcrls Siglech Gpr34 Olfml3") >= 2
    myeloid = hits("Csf1r Aif1 Hexb C1qa C1qb C1qc") >= 2
    cycle = hits("Mki67 Top2a Cdk1 Birc5") >= 2
    home = hits("P2ry12 Tmem119 Cx3cr1 Sall1") >= 3
    stress = hits("Fos Jun Hspa1a Dusp1 Ccl3 Ccl4") >= 4
    late = hits("Lpl Cst7 Gpnmb Itgax") > 0
    triple = hits(tri) == 3
    return pd.DataFrame(
        {
            "resident": resident & myeloid,
            "cycling": cycle,
            "home": home,
            "stress": stress,
            "late": late,
            "triple": triple,
            "high": x[tri.split()].ge(2).all(axis=1),
            "triple_home": triple & home,
            "triple_lowDAM": triple & home & ~late,
            "triple_stress": triple & stress,
            "xist": x.XIST.gt(0).where(x.XIST.notna()).astype(float),
        }
    )


def profiles(o, counts, log, state, tag):
    label = pd.read_pickle(RUN / f"{tag}.pkl")
    ids = label.index
    meta = o.loc[ids]
    for col in ["group", "gse", "sample_id", "cluster"]:
        cross = pd.crosstab(label.rename("stage2"), meta[col])
        save(cross, f"{tag}_by_{col}")
        if col != "cluster":
            save(cross.div(cross.sum(axis=0), axis=1), f"{tag}_within_{col}")
            save(cross.div(cross.sum(axis=1), axis=0), f"{tag}_fraction_{col}")
    mean = log.loc[ids].groupby(label).mean()
    save(mean, tag + "_means")
    subset = counts.loc[ids]
    det = subset.gt(0).astype(float).mask(subset.isna()).groupby(label).mean()
    save(det, tag + "_detection")
    research = meta.gse.ne(TPM)
    table = state.loc[ids[research]].groupby(label).mean()
    table["counts_n"] = research.groupby(label).sum()
    table["median_total"] = meta.total_counts.where(research).groupby(label).median()
    table["n_studies"] = meta.gse.groupby(label).nunique()
    table["n_samples"] = meta.sample_id.groupby(label).nunique()
    table["n"] = label.value_counts()
    for name, genes in PANELS.items():
        table[name] = mean[genes].mean(axis=1)
    save(table, "profiles_" + tag)
    return label


def frequencies(o, counts, log, state):
    m = o.loc[o.group.isin(["SMA", "Con"])]
    f = state.loc[m.index]
    resident = f.resident & ~f.cycling
    masks = {
        "all": m.selected,
        "noncycling": resident,
        "core": resident & m.core,
        "high_stress": resident & f.stress,
        "lower_stress": resident & ~f.stress,
        "cycling": f.cycling & f.resident,
        "xist_pos": resident & f.xist.eq(1),
        "xist_neg": resident & f.xist.eq(0),
    }
    stress = log.loc[m.index, PANELS["Dissociation"]].mean(axis=1)
    depth = pd.cut(
        m.total_counts, [0, 1500, 2000, 3000, 5000, 8000, 12000, np.inf], right=False
    ).cat.codes
    strata = {
        "raw": depth * 0,
        "depth": depth,
        "depth_stress": depth * 5 + pd.qcut(stress, 5, labels=False),
        "depth_xist": depth * 2 + f.xist,
    }
    rows = []
    for subset, mask in masks.items():
        for adjustment, keys in strata.items():
            sizes = pd.crosstab(keys[mask], m.group[mask]).reindex(
                columns=["SMA", "Con"], fill_value=0
            )
            idx = mask & keys.isin(sizes.index[sizes.min(axis=1) >= 5])
            if not idx.any():
                continue
            weights = keys[idx].value_counts(normalize=True)
            record = {}
            for group in ["SMA", "Con"]:
                keep = idx & m.group.eq(group)
                record[group + "_n"] = f[keep].sum()
                record[group + "_total"] = keep.sum()
                record[group] = f[keep].groupby(keys[keep]).mean().mul(weights, axis=0).sum()
            out = pd.DataFrame(record)
            out["ratio"] = out.SMA / out.Con.replace(0, np.nan)
            rows.append(
                out.rename_axis("state").reset_index().assign(subset=subset, adjust=adjustment)
            )
    save(pd.concat(rows), "frequencies", False)
    for pop, keep in {"all": o.selected, "noncycling": state.resident & ~state.cycling}.items():
        use = o.gse.ne(TPM) & keep
        for name in ["sample_id", "group", "gse"]:
            grouped = state.loc[use].groupby(o[name])
            tab = grouped.sum()
            tab["n"] = grouped.size()
            tab["triple_fraction"] = tab.triple / tab.n
            tab["home_fraction"] = tab.triple_home / tab.n
            save(tab, f"states_{pop}_{name}")


def trace(first, labels, state):
    history = pd.read_csv(HERE / "reference.csv.gz")
    qc = first.index
    selection = first.index[first.selected]
    records = []
    membership = {}
    for key, ids in history.groupby("reference").cell_uid:
        ids = pd.Index(ids)
        kept = ids.intersection(qc)
        picked = ids.intersection(selection)
        records.append(
            {
                "reference": key,
                "start": len(ids),
                "qc": len(kept),
                "stage1": len(picked),
                "core": int(first.loc[picked, "core"].sum()),
            }
        )
        membership[key] = ids
    save(pd.DataFrame(records), "history", False)
    membership["triple_noncycling"] = state.index[state.resident & ~state.cycling & state.triple]
    for tag, lab in {"first": first.cluster, **labels}.items():
        table = {
            key: lab.loc[lab.index.intersection(ids)].value_counts()
            for key, ids in membership.items()
        }
        save(
            pd.DataFrame(table).fillna(0).astype(int).sort_index().rename_axis("cluster"),
            "history_" + tag,
        )


def overlaps(labels):
    records = []
    for a, b in combinations(labels, 2):
        idx = labels[a].index.intersection(labels[b].index)
        one, two = labels[a].loc[idx], labels[b].loc[idx]
        pair = pd.crosstab(one.rename(a), two.rename(b))
        save(pair, "cross_" + a + "_" + b)
        for l, r, ln, rn in [(one, two, a, b), (two, one, b, a)]:
            comp = match(l.to_numpy(), r.to_numpy())
            records.append(comp.assign(reference=ln, compared=rn, shared_cells=len(l)))
    save(pd.concat(records), "matches", False)


def main():
    first = pd.read_pickle(RUN / "first.pkl")
    o = first[first.selected]
    counts = pd.read_pickle(RUN / "panel.pkl").loc[o.index]
    log = np.log1p(counts.div(o.total_counts, axis=0) * 1e4)
    state = flags(counts.loc[o.gse.ne(TPM)]).reindex(o.index)
    o = o.copy()
    frequencies(o, counts, log, state.astype(float).fillna(0).astype(bool).assign(xist=state.xist))
    labels = {tag: profiles(o, counts, log, state.astype(float), tag) for tag in TAGS}
    trace(first, labels, state.loc[o.gse.ne(TPM)].astype(float).fillna(0).astype(bool))
    overlaps(labels)
    print(len(labels), "partitions", len(o), "selected")


if __name__ == "__main__":
    main()
