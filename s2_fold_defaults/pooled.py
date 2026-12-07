#!/usr/bin/env python3
# One slope/intercept per chemistry from every structure that passes the filters, all datasets pooled: best setting, how flat the top is, and leave-one-dataset-out and leave-one-organism-out tests; writes pooled_summary{tag}.tsv and pooled_heldout{tag}.tsv
import argparse, os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DEFAULTS = {"dms": (4.6, -2.0), "nai": (2.2, -0.8)}
ap = argparse.ArgumentParser()
ap.add_argument("--min-auroc", type=float, default=0.7)
ap.add_argument("--tag", default="")
ap.add_argument("--tasks", default=os.path.join(HERE, "tasks_all.tsv"), help="units with coverage_readable and auroc")
ap.add_argument("--grids", nargs="+", default=[os.path.join(HERE, "grids")], help="grid roots, first match wins")
ap.add_argument("--out", default=HERE)
args = ap.parse_args()
ds = pd.read_csv(f"{ROOT}/datasets.tsv", sep="\t").set_index("dataset")
t = pd.read_csv(args.tasks, sep="\t")
t = t[t.dataset.isin(ds.index[ds.in_paper == "yes"]) & (t.coverage_readable.fillna(0) >= 0.7) & (t.auroc >= args.min_auroc)].copy()
t["chem"] = t.dataset.map(ds.chemical.str.lower())
t["organism"] = t.dataset.map(ds.organism)


def load(chem, r):
    sub = "grids_dms2" if chem == "dms" else "grids_wide"
    for g in args.grids:
        for f in (f"{g}/{r.dataset}/{r.group}/{r.structure}/mFMI.csv", f"{g}/{sub}/{r.dataset}/{r.group}/{r.structure}/mFMI.csv"):
            if os.path.exists(f):
                d = pd.read_csv(f, sep=";", index_col=0)
                d.columns = [round(float(c), 3) for c in d.columns]
                d.index = [round(float(i), 3) for i in d.index]
                return d
    raise FileNotFoundError(f"no grid for {r.dataset} {r.group} {r.structure}")


def fmt(s, i):
    return f"{s:g} / {0.0 if round(i, 3) == 0 else i:g}"


summary, held = [], []
for chem, (S0, I0) in DEFAULTS.items():
    u = t[t.chem == chem].reset_index(drop=True)
    grids = [load(chem, r) for r in u.itertuples()]
    sl, it = list(grids[0].index), list(grids[0].columns)
    st = np.stack([g.values for g in grids])
    di, dj = sl.index(S0), it.index(I0)

    def best(g):
        tied = np.argwhere(g >= np.nanmax(g) - 1e-6)
        return tuple(tied[np.argmin([(sl[i] - S0) ** 2 + (it[j] - I0) ** 2 for i, j in tied])])

    def per_unit(mask):
        return np.nanmean(st[mask], 0)

    def per_dataset(mask):
        return np.nanmean([np.nanmean(st[mask & (u.dataset == d).values], 0) for d in u.dataset[mask].unique()], 0)

    row = dict(chem=chem, default=fmt(S0, I0), units=len(u), structures=u.structure.nunique(), datasets=u.dataset.nunique(), organisms=u.organism.nunique())
    for name, f in (("unit", per_unit), ("dataset", per_dataset)):
        g = f(np.ones(len(u), bool))
        b = best(g)
        near = np.argwhere(g >= g[b] - 0.005)
        row.update({f"best_{name}": fmt(sl[b[0]], it[b[1]]), f"gain_{name}": g[b] - g[di, dj], f"near_{name}": len(near),
                    f"near_slopes_{name}": f"{min(sl[i] for i, _ in near):g}-{max(sl[i] for i, _ in near):g}",
                    f"near_intercepts_{name}": f"{min(it[j] for _, j in near) + 0.0:g} to {max(it[j] for _, j in near) + 0.0:g}".replace("-0 ", "0 ").replace("to -0", "to 0")})
    for key in ("dataset", "organism"):
        ch = []
        for k in u[key].unique():
            out = (u[key] == k).values
            c = best(per_unit(~out))
            d = float(np.nanmean(st[out][:, c[0], c[1]] - st[out][:, di, dj]))
            ch.append(d)
            held.append(dict(chem=chem, left_out=key, block=k, units=int(out.sum()), picked=fmt(sl[c[0]], it[c[1]]), change=d))
        ch = np.array(ch)
        picks = pd.Series([h["picked"] for h in held if h["chem"] == chem and h["left_out"] == key]).value_counts()
        row.update({f"lo{key[0]}o_n": len(ch), f"lo{key[0]}o_mean": ch.mean(), f"lo{key[0]}o_better": int((ch > 0.005).sum()),
                    f"lo{key[0]}o_same": int((abs(ch) <= 0.005).sum()), f"lo{key[0]}o_worse": int((ch < -0.005).sum()), f"lo{key[0]}o_worst": ch.min(),
                    f"lo{key[0]}o_picks": ", ".join(f"{s} ({n})" for s, n in picks.items())})
    summary.append(row)
s = pd.DataFrame(summary)
s.to_csv(os.path.join(args.out, f"pooled_summary{args.tag}.tsv"), sep="\t", index=False, float_format="%.4f")
pd.DataFrame(held).to_csv(os.path.join(args.out, f"pooled_heldout{args.tag}.tsv"), sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 250)
print(s.T.to_string())
