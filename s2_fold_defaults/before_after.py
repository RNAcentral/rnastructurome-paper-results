#!/usr/bin/env python3
# From the rf-jackknife grids: each dataset tuned on its own structures (held-out and in-sample), and each chemistry's pooled best and chosen setting against its default; writes tuning<tag>.tsv and fixed_settings<tag>.tsv
import argparse, glob, os
import numpy as np
import pandas as pd
import yaml
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

HERE = os.path.dirname(os.path.abspath(__file__))
GRIDS = os.path.join(HERE, "grids")
META = os.path.join(REPO, "shared/data/metadata")
CHEM_LABEL = {"dms": "DMS", "nai": "NAI", "2a3": "2A3"}
DEFAULTS = {"dms": (4.6, -2.0), "nai": (2.2, -0.8), "2a3": (1.0, -0.4)}
FALLBACK = (1.8, -0.6)
MIN_STRUCT = 3
# the new pipeline default where it is not the pooled best
CHOSEN = {"nai": (2.2, -0.6)}
ap = argparse.ArgumentParser()
ap.add_argument("--min-auroc", type=float, default=0.0, help="keep only structures whose rf-eval AUROC (replicate mean) is at least this")
ap.add_argument("--tag", default="", help="suffix for the output files")
ap.add_argument("--min-coverage", type=float, default=0.7, help="keep only structures with at least this share of probe-readable bases measured in every replicate")
args = ap.parse_args()
# units: the structures listed by make_tasks.py (reactivity in the window, no duplicate copies, >= 30% paired)
tasks = pd.read_csv(os.path.join(HERE, "tasks_all.tsv"), sep="\t")
# the paper's datasets, one list for every figure (../shared/datasets.tsv)
PAPER = set(pd.read_csv(os.path.join(HERE, "..", "shared", "datasets.tsv"), sep="\t").query("in_paper == 'yes'").dataset)
tasks = tasks[tasks.dataset.isin(PAPER)]
tasks = tasks[tasks.coverage_readable.fillna(0) >= args.min_coverage]
UNITS = set(tasks[tasks.auroc >= args.min_auroc][["dataset", "group", "structure"]].itertuples(index=False, name=None))

meta = {}
for f in glob.glob(f"{META}/[DS]*/rnastruct*.yaml"):
    y = yaml.safe_load(open(f))
    if y and "dataset_id" in y:
        meta[y["dataset_id"]] = y


def chem_key(ds):
    c = meta[ds]["experiment"]["chemical"].lower()
    return c if c in DEFAULTS else "other"


def load(gdir, keep):
    out = {}
    for f in glob.glob(f"{gdir}/*/*/*/mFMI.csv"):
        ds, g, s = f.split("/")[-4:-1]
        if ds not in keep or (ds, g, s) not in UNITS:
            continue
        d = pd.read_csv(f, sep=";", index_col=0)
        d.columns = [round(float(c), 3) for c in d.columns]
        d.index = [round(float(i), 3) for i in d.index]
        out[(ds, g, s)] = d
    return out


def fmt(s, i):
    return f"{s:g} / {0.0 if round(i, 3) == 0 else i:g}"


by_chem = {}
for ds in meta:
    by_chem.setdefault(chem_key(ds), set()).add(ds)
tuned, fixed = [], []
for chem, dsets in by_chem.items():
    # every chemistry on the wide grid (slope 0-5.2, intercept -2.4 to 1.2): DMS in grids_dms2, the others in grids_wide
    grids = load(os.path.join(GRIDS, "grids_dms2" if chem == "dms" else "grids_wide"), dsets)
    if not grids:
        continue
    keys = list(grids)
    slopes, inters = list(grids[keys[0]].index), list(grids[keys[0]].columns)
    stack = np.stack([grids[k].values for k in keys])
    idx = pd.DataFrame(keys, columns=["dataset", "group", "structure"])
    ds_, di_ = DEFAULTS.get(chem, FALLBACK)
    di, dj = slopes.index(round(ds_, 3)), inters.index(round(di_, 3))

    def pooled(mask):
        sub = idx[mask]
        return np.nanmean([np.nanmean(stack[sub.index[sub.dataset == d]], 0) for d in sub.dataset.unique()], 0)

    def best(g):
        # tied cells (flat plateaus are common on short structures): the one nearest the chemistry default
        tied = np.argwhere(g >= np.nanmax(g) - 1e-6)
        k = np.argmin([(slopes[i] - ds_) ** 2 + (inters[j] - di_) ** 2 for i, j in tied])
        return tuple(tied[k])

    # one setting for the whole chemistry: the pooled best and, where different, the chosen default; each dataset counted once
    if chem in DEFAULTS:
        pi, pj = best(pooled(idx.dataset.notna()))
        settings = [("pooled best", slopes[pi], inters[pj])] + ([("chosen", *CHOSEN[chem])] if chem in CHOSEN else [])
        for kind, s_, i_ in settings:
            si, sj = slopes.index(round(s_, 3)), inters.index(round(i_, 3))
            per_ds = [idx.index[idx.dataset == d] for d in idx.dataset.unique()]
            diff = [np.mean(stack[n, si, sj] - stack[n, di, dj]) for n in per_ds]
            fixed.append(dict(chemistry=CHEM_LABEL[chem], setting=fmt(s_, i_), kind=kind, default=fmt(ds_, di_), datasets=len(diff), structures=len(idx),
                              better=int(sum(x > 0.005 for x in diff)), worse=int(sum(x < -0.005 for x in diff)),
                              mfmi_default=np.mean([np.mean(stack[n, di, dj]) for n in per_ds]), mfmi_setting=np.mean([np.mean(stack[n, si, sj]) for n in per_ds]),
                              mean_change=np.mean(diff), worst=np.min(diff)))

    # each dataset with enough structures tuned on its own: held out one structure at a time, and in-sample
    for d in sorted(idx.dataset.unique()):
        sub = idx[idx.dataset == d]
        if sub.structure.nunique() < MIN_STRUCT:
            continue
        oi, oj = best(pooled(idx.dataset == d))
        held, default, insample = [], [], []
        for n in sub.index:
            g = stack[n]
            default.append(g[di, dj])
            insample.append(g[oi, oj])
            hi, hj = best(pooled((idx.dataset == d) & (idx.structure != idx.structure[n])))
            held.append(g[hi, hj])
        tuned.append(dict(order=("dms", "nai", "2a3", "other").index(chem), dataset=d, chemistry=meta[d]["experiment"]["chemical"],
                          organism=meta[d]["organism"]["scientific_name"], structures=sub.structure.nunique(),
                          mfmi_default=np.mean(default), mfmi_heldout=np.mean(held), mfmi_insample=np.mean(insample)))

t = pd.DataFrame(tuned).sort_values(["order", "dataset"]).drop(columns="order")
t["change_heldout"] = t.mfmi_heldout - t.mfmi_default
t["change_insample"] = t.mfmi_insample - t.mfmi_default
t.to_csv(os.path.join(HERE, f"tuning{args.tag}.tsv"), sep="\t", index=False, float_format="%.4f")
order = {"DMS": 0, "NAI": 1, "2A3": 2}
pd.DataFrame(fixed).sort_values("chemistry", key=lambda c: c.map(order), kind="stable").to_csv(
    os.path.join(HERE, f"fixed_settings{args.tag}.tsv"), sep="\t", index=False, float_format="%.4f")
