#!/usr/bin/env python3
# Per dataset, mFMI at the chemical default vs after rf-jackknife: tuned on the dataset's own structures (held-out) or extrapolated from other datasets of the same chemistry; writes before_after<tag>.png/pdf, before_after<tag>_summary.tsv and fixed_settings<tag>.tsv
import argparse, glob, os
import numpy as np
import pandas as pd
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

HERE = os.path.dirname(os.path.abspath(__file__))
GRIDS = os.path.join(HERE, "grids")
META = os.path.join(REPO, "data/metadata")
INK, MUTED, GRID = "#0b0b0b", "#6f6e69", "#e4e3df"
CHEM_COL = {"dms": "#0072B2", "nai": "#D55E00", "2a3": "#009E73", "other": "#7b5ea7"}
CHEM_LABEL = {"dms": "DMS", "nai": "NAI", "2a3": "2A3", "other": "NAI-N3, 1M7"}
DEFAULTS = {"dms": (4.6, -2.0), "nai": (2.2, -0.8), "2a3": (1.0, -0.4)}
FALLBACK = (1.8, -0.6)
SHORT = {"Saccharomyces cerevisiae": "S. cerevisiae", "Escherichia coli": "E. coli", "Homo sapiens": "H. sapiens",
         "Porcine epidemic diarrhea virus": "PEDV", "Murine norovirus": "Murine norovirus", "Influenza A virus": "Influenza A",
         "Yellow fever virus": "Yellow fever", "West Nile virus": "West Nile", "Dengue virus": "Dengue", "Zika virus": "Zika"}
MIN_STRUCT = 3
# fixed settings compared with each chemistry's default, besides the pooled optimum
# also list the pooled optima (DMS 3.0 / -0.6, NAI 1.2 / 0) and the NAI candidate 0.8 / 0; the pooled optimum row repeats one of them
CANDIDATES = {"dms": [(4.6, -0.8), (4.8, -0.8), (2.0, -0.2), (2.6, -0.2), (1.8, -0.6), (3.0, -0.6)], "nai": [(2.2, -0.6), (2.0, -0.2), (3.0, -0.4), (1.2, 0.0), (0.8, 0.0)],
              "2a3": [(0.8, -0.2), (1.4, -1.0)], "other": [(1.8, -0.6)]}
ap = argparse.ArgumentParser()
ap.add_argument("--min-auroc", type=float, default=0.0, help="keep only structures whose rf-eval AUROC (replicate mean) is at least this")
ap.add_argument("--tag", default="", help="suffix for the output files")
ap.add_argument("--min-coverage", type=float, default=0.7, help="keep only structures with at least this share of probe-readable bases measured in every replicate")
args = ap.parse_args()
# units: the structures listed by make_tasks.py (reactivity in the window, no duplicate copies, >= 30% paired)
tasks = pd.read_csv(os.path.join(HERE, "tasks_all.tsv"), sep="\t")
# the paper's datasets, one list for every figure (../datasets.tsv)
PAPER = set(pd.read_csv(os.path.join(HERE, "..", "datasets.tsv"), sep="\t").query("in_paper == 'yes'").dataset)
tasks = tasks[tasks.dataset.isin(PAPER)]
tasks = tasks[tasks.coverage_readable.fillna(0) >= args.min_coverage]
UNITS = set(tasks[tasks.auroc >= args.min_auroc][["dataset", "group", "structure"]].itertuples(index=False, name=None))
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 8, "xtick.labelsize": 6.5,
                     "ytick.labelsize": 6.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": INK, "axes.linewidth": 0.6, "pdf.fonttype": 42})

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


by_chem = {}
for ds in meta:
    by_chem.setdefault(chem_key(ds), set()).add(ds)
rows, pooled_opt, fixed = [], {}, []
for chem, dsets in by_chem.items():
    # every chemistry on the wide grid (slope 0-5.2, intercept -2.4 to 1.2): DMS in grids_dms2, the others in grids_wide once synced, else the first run
    other = "grids_wide" if os.path.isdir(os.path.join(GRIDS, "grids_wide")) else "grids"
    grids = load(os.path.join(GRIDS, "grids_dms2" if chem == "dms" else other), dsets)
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

    pi, pj = best(pooled(idx.dataset.notna()))
    pooled_opt[chem] = (slopes[pi], inters[pj])
    for s_, i_ in [(slopes[pi], inters[pj])] + CANDIDATES.get(chem, []):
        if round(s_, 3) not in slopes or round(i_, 3) not in inters:
            continue
        si, sj = slopes.index(round(s_, 3)), inters.index(round(i_, 3))
        # mean_mfmi and default_mfmi: mean over datasets of each dataset's mean mFMI at this setting and at the default
        diff = [np.mean(stack[idx.index[idx.dataset == d], si, sj] - stack[idx.index[idx.dataset == d], di, dj]) for d in idx.dataset.unique()]
        fixed.append(dict(chem=chem, setting=f"{s_:g} / {i_:g}", pooled_optimum=(si, sj) == (pi, pj), datasets=len(diff), structures=len(idx),
                          better=int(sum(x > 0.005 for x in diff)), worse=int(sum(x < -0.005 for x in diff)), mean_change=np.mean(diff), worst=np.min(diff),
                          mean_mfmi=np.mean([np.mean(stack[idx.index[idx.dataset == d], si, sj]) for d in idx.dataset.unique()]),
                          default_mfmi=np.mean([np.mean(stack[idx.index[idx.dataset == d], di, dj]) for d in idx.dataset.unique()])))
    for d in sorted(idx.dataset.unique()):
        sub = idx[idx.dataset == d]
        n_struct = sub.structure.nunique()
        other = idx.dataset != d
        ei, ej = best(pooled(other)) if other.any() else (None, None)
        own = pooled(idx.dataset == d)
        oi, oj = best(own)
        held, extrap, default, insample = [], [], [], []
        for n in sub.index:
            g = stack[n]
            default.append(g[di, dj])
            if ei is not None:
                extrap.append(g[ei, ej])
            insample.append(g[oi, oj])
            if n_struct >= MIN_STRUCT:
                m = (idx.dataset == d) & (idx.structure != idx.structure[n])
                hi, hj = best(pooled(m))
                held.append(g[hi, hj])
        rows.append(dict(dataset=d, chem=chem, n=n_struct, default=np.mean(default), individual_heldout=np.mean(held) if held else np.nan,
                         individual_insample=np.mean(insample), extrapolated=np.mean(extrap) if extrap else np.nan,
                         own_slope=slopes[oi], own_intercept=inters[oj],
                         extrap_slope=slopes[ei] if ei is not None else np.nan, extrap_intercept=inters[ej] if ej is not None else np.nan,
                         rna_type=meta[d]["experiment"].get("rna_type"),
                         label=f"{d[-5:]}  {SHORT.get(meta[d]['organism']['scientific_name'], meta[d]['organism']['scientific_name'])}"))
res = pd.DataFrame(rows)
res["d_individual"] = res.individual_heldout - res["default"]
res["d_extrapolated"] = res.extrapolated - res["default"]
res.drop(columns="label").to_csv(os.path.join(HERE, f"before_after{args.tag}_summary.tsv"), sep="\t", index=False)
fixed = pd.DataFrame(fixed)
fixed.to_csv(os.path.join(HERE, f"fixed_settings{args.tag}.tsv"), sep="\t", index=False)

order = [c for c in ("dms", "nai", "2a3", "other") if c in set(res.chem)]
ypos, y, headers = {}, 0, {}
for c in order:
    headers[c] = y
    y += 1.2
    for _, r in res[res.chem == c].sort_values("default", ascending=False).iterrows():
        ypos[r.dataset] = y
        y += 1
    y += 0.9

fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.6, 0.2 * len(res) + 3.4), sharey=True, gridspec_kw=dict(width_ratios=[1.7, 1], wspace=0.04))
for _, r in res.iterrows():
    yy, col = ypos[r.dataset], CHEM_COL[r.chem]
    ax.axhline(yy, color=GRID, lw=0.4, zorder=0)
    vals = [v for v in (r["default"], r.individual_heldout, r.extrapolated) if not np.isnan(v)]
    ax.plot([min(vals), max(vals)], [yy, yy], color=GRID, lw=2.4, zorder=1, solid_capstyle="round")
    ax.scatter(r["default"], yy, s=20, facecolor="white", edgecolor=col, linewidth=1.1, zorder=3)
    if not np.isnan(r.individual_heldout):
        ax.scatter(r.individual_heldout, yy, s=22, marker="D", color=col, zorder=4)
        ax.scatter(r.individual_insample, yy, s=14, marker="|", color=MUTED, linewidth=0.9, zorder=2)
    if not np.isnan(r.extrapolated):
        ax.scatter(r.extrapolated, yy, s=20, marker="o", color=col, zorder=4, alpha=0.55 if not np.isnan(r.individual_heldout) else 1)
    if not np.isnan(r.d_individual):
        bx.scatter(r.d_individual, yy, s=22, marker="D", color=col, zorder=4)
    if not np.isnan(r.d_extrapolated):
        bx.scatter(r.d_extrapolated, yy, s=20, marker="o", color=col, zorder=4, alpha=0.55 if not np.isnan(r.individual_heldout) else 1)
    bx.axhline(yy, color=GRID, lw=0.4, zorder=0)
ax.set_yticks(list(ypos.values()))
ax.set_yticklabels([f"{res.set_index('dataset').loc[d, 'label']}  (n={res.set_index('dataset').loc[d, 'n']}"
                    + ("" if res.set_index("dataset").loc[d, "rna_type"] == "total" else ", " + str(res.set_index("dataset").loc[d, "rna_type"]))
                    + ")" for d in ypos], fontsize=6)
for c in order:
    sub = res[res.chem == c]
    ax.text(0.26, headers[c] + 0.2, f"{CHEM_LABEL[c]}  (default {DEFAULTS.get(c, FALLBACK)[0]:g} / {DEFAULTS.get(c, FALLBACK)[1]:g})", fontsize=7, fontweight="bold", color=CHEM_COL[c], va="center")
    bx.text(0.995, headers[c] + 0.2, f"median: own {sub.d_individual.median():+.3f} (n={sub.d_individual.notna().sum()}), extrap. {sub.d_extrapolated.median():+.3f}",
            fontsize=6, color=CHEM_COL[c], va="center", ha="right", transform=bx.get_yaxis_transform())
ax.set_ylim(y - 0.4, -0.5)
ax.set_xlim(0.25, 1.02)
ax.set_xlabel("mFMI vs reference structure (before = open circle)")
bx.axvline(0, color=MUTED, lw=0.6)
bx.set_xlabel("change in mFMI vs default")
lo = np.nanmin([res.d_individual.min(), res.d_extrapolated.min()]); hi = np.nanmax([res.d_individual.max(), res.d_extrapolated.max()])
bx.set_xlim(min(-0.12, lo - 0.02), hi + 0.03)
for a in (ax, bx):
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
    a.tick_params(axis="y", length=0)
bx.spines["left"].set_visible(False)
h = [Line2D([], [], marker="o", ls="", mfc="white", mec=INK, label="before: chemical default", markersize=4.5),
     Line2D([], [], marker="D", ls="", color=INK, label="after: tuned on own structures, held-out", markersize=4),
     Line2D([], [], marker="|", ls="", color=MUTED, label="own structures, in-sample (optimistic)", markersize=5),
     Line2D([], [], marker="o", ls="", color=INK, alpha=0.55, label="after: extrapolated from other datasets", markersize=4.5)]
fig.legend(handles=h, loc="upper center", ncol=2, frameon=False, fontsize=6.3, handletextpad=0.3, bbox_to_anchor=(0.6, 1.0))
fig.text(0.01, 0.005, "Own tuning needs >= 3 reference structures; held-out = tuned without the structure it is scored on. DMS grid: intercept to +1.2; "
         "other chemistries: first-run grid (intercept to -0.2). Library type shown when not total RNA.", fontsize=5.6, color=MUTED)
fig.subplots_adjust(left=0.27, right=0.98, top=0.945, bottom=0.075)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(HERE, f"before_after{args.tag}.{ext}"), dpi=300)
pd.set_option("display.width", 220)
print(res.drop(columns=["label"]).round(3).to_string(index=False))
print(f"\nunits {len(UNITS)} (AUROC >= {args.min_auroc}); fixed settings vs default, per dataset:")
print(fixed.round(3).to_string(index=False))
