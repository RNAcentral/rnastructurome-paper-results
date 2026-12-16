#!/usr/bin/env python3
# Supplementary Fig. S3: a ROC example, b AUROC against standalone RNA Framework and ShapeMapper 2; reads scores.tsv and pairs.tsv (from score.py) and standalone/
import csv, glob, json, os, re, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "shared", "lib"))
from common import paired_mask, read_db, read_xml
import yaml
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

PIPE_RES = os.path.join(REPO, "shared/data/release28")
REFS = os.path.join(REPO, "shared/data/references")
PIPE, RF, SM, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#0b0b0b", "#6f6e69", "#e4e3df"
TOOLS = [("pipeline", "nf-core/rnastructurome", PIPE, "o"), ("rnaframework", "RNA Framework", RF, "s"), ("shapemapper", "ShapeMapper 2", SM, "D")]
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 8,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.linewidth": 0.6, "pdf.fonttype": 42})

# accuracy datasets
SHAPE = {"00025": "o", "00140": "D", "00035": "s"}
DSNAME = {"00025": "SARS-CoV-2, NAI in vitro", "00140": "$\\it{E.\\,coli}$, DMS", "00035": "$\\it{S.\\,cerevisiae}$, DMS in vivo"}
QC_MIN = 0.5
# ROC example: yeast 18S rRNA in vivo, A and C only; the longest structure all three tools measure at >= 70% in every replicate
ROC = ("rnastruct00035", "BY4741", "URS00005F2C2D_559292", 1, 1800, "URS00005F2C2D_559292__18S_rRNA", "saccharomyces_cerevisiae/rfeval/small_rna.db")

sc = pd.read_csv(os.path.join(HERE, "scores.tsv"), sep="\t")
pairs = pd.read_csv(os.path.join(HERE, "pairs.tsv"), sep="\t")
sc["ds"] = sc.dataset.str[-5:]
pairs["ds"] = pairs.dataset.str[-5:]


def category(row):
    # molecule class used for the coverage panel
    name = row.structure.split("__")[-1].replace("_rRNA", " rRNA")
    if row.ds in ("00025", "00031"):
        return f"{row.ds}  SARS-CoV-2 elements"
    if row.ds == "00140":
        return f"00140  E. coli {name}"
    if "tRNA" in name:
        return "00035  yeast tRNAs"
    if "rRNA" in name:
        return f"00035  yeast {name}"
    return "00035  yeast snRNAs, RNase P/MRP"


sc["category"] = sc.apply(category, axis=1)
wide = sc.pivot_table(index=["ds", "group", "structure"], columns="tool", values="auroc").reset_index()


def tidy(ax, keep=("left", "bottom")):
    for sp in ("top", "right", "left", "bottom"):
        ax.spines[sp].set_visible(sp in keep)


def load(tool, ds, label, rec):
    if tool == "pipeline":
        return read_xml(f"{PIPE_RES}/{ds}/norm/{label}/xml/{rec}.xml")[2]
    if tool == "rnaframework":
        return read_xml(f"{HERE}/standalone/rnaframework/{ds}/{label}/{rec}.xml")[2]
    lines = open(f"{HERE}/standalone/shapemapper/{ds}/{label}/{label}_{rec}_profile.txt").read().splitlines()
    col = lines[0].split("\t").index("Norm_profile")
    return np.array([float(l.split("\t")[col]) for l in lines[1:]])


def panel_roc(ax):
    ds, group, rec, s, e, sid, dbp = ROC
    seq, dot = read_db(f"{REFS}/release28/{dbp}")[sid]
    out = {}
    ax.plot([0, 1], [0, 1], color=MUTED, lw=0.6, ls=(0, (3, 2)))
    for t, lab, col, _ in TOOLS:
        vs = [load(t, ds, f"{group}_{r}", rec) for r in (1, 2)]
        L = min(len(v) for v in vs)
        p = np.nanmean(np.vstack([v[:L] for v in vs]), 0)[s - 1:e]
        n = min(len(p), len(dot))
        p = np.where([b in "AC" for b in seq.upper()[:n]], p[:n], np.nan)
        m = ~np.isnan(p)
        unp = ~paired_mask(dot[:n])[m]
        order = np.argsort(-p[m], kind="stable")
        tpr = np.concatenate([[0], np.cumsum(unp[order]) / unp.sum()])
        fpr = np.concatenate([[0], np.cumsum(~unp[order]) / (~unp).sum()])
        auc = float(sc[(sc.dataset == ds) & (sc.group == group) & (sc.structure == sid) & (sc.tool == t)].auroc.iloc[0])
        ax.plot(fpr, tpr, color=col, lw=1.1, label=f"{auc:.2f}  ({m.sum()} nt)")
        out[t] = {"auroc": auc, "positions": int(m.sum())}
    ax.legend(loc="lower right", fontsize=5.5, frameon=False, handlelength=1.0, borderaxespad=0.1, title="AUROC (A/C scored)", title_fontsize=5.5)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("false positive rate (paired)")
    ax.set_ylabel("true positive rate (unpaired)")
    ax.set_title("$\\it{S.\\,cerevisiae}$ 18S rRNA, in vivo", loc="left", fontsize=7, color=INK)
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    tidy(ax)
    return out


def scatter(ax, other, label, color):
    # AUROC of both tools over the positions both report, for structures passing the S4 rules (>= 70% readable bases in every replicate, one copy per family)
    d = pairs[(pairs.other == other) & pairs.ds.isin(SHAPE) & (pairs.passes == 1)].dropna(subset=["auroc_pipeline", "auroc_other"])
    lims = (0.42, 0.97)
    ax.plot(lims, lims, color=MUTED, lw=0.6, ls=(0, (3, 2)), zorder=1)
    for ds, mk in SHAPE.items():
        x = d[d.ds == ds]
        if len(x):
            ax.scatter(x.auroc_other, x.auroc_pipeline, marker=mk, s=20, lw=0, color=color, zorder=3)
    diff = d.auroc_pipeline - d.auroc_other
    ax.text(0.03, 0.97, f"n = {len(d)}\nmedian Δ = {diff.median():+.3f}", transform=ax.transAxes, va="top", fontsize=6, color=INK)
    ax.set_xlim(*lims)
    ax.set_ylim(*lims)
    ax.set_aspect("equal")
    ax.set_xlabel(f"AUROC, {label}")
    ax.set_ylabel("AUROC, nf-core/rnastructurome")
    ax.set_title(f"vs {label}", loc="left", fontsize=7, color=INK)
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    tidy(ax)
    return {"n": int(len(d)), "median_diff": float(diff.median()), "min_diff": float(diff.min()), "max_diff": float(diff.max()),
            "within_0.005": int((diff.abs() <= 0.005).sum()), "pipeline_ahead": int((diff > 0.005).sum()), "pipeline_behind": int((diff < -0.005).sum()),
            "rows": d.assign(diff=diff)[["ds", "group", "structure", "n_common", "auroc_pipeline", "auroc_other", "diff"]].to_dict("records"),
            "by_dataset": {ds: float((d[d.ds == ds].auroc_pipeline - d[d.ds == ds].auroc_other).median()) for ds in SHAPE if (d.ds == ds).any()}}


def letter(fig, x, a, k):
    # panel letter at figure x, just above the axes title (or the axes when it has none)
    ext = a.title.get_window_extent() if a.get_title(loc="left") else a.get_window_extent()
    y = ext.transformed(fig.transFigure.inverted()).y1
    fig.text(x, y + 0.006, k, fontsize=9, fontweight="bold", va="bottom", ha="left")


def left_edge(fig, a):
    return a.yaxis.label.get_window_extent().transformed(fig.transFigure.inverted()).x0


# S3: a ROC example, b AUROC against RNA Framework and ShapeMapper 2
fig = plt.figure(figsize=(7.1, 2.35))
top = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 0.55], wspace=0.42, left=0.07, right=0.99, top=0.86, bottom=0.17)
ax = {"roc": fig.add_subplot(top[0]), "rf": fig.add_subplot(top[1]), "sm": fig.add_subplot(top[2]), "leg": fig.add_subplot(top[3])}
# b sits a little further from a
for k in ("rf", "sm"):
    p = ax[k].get_position()
    ax[k].set_position([p.x0 + 0.03, p.y0, p.width, p.height])
data = {"roc_example": panel_roc(ax["roc"]),
        "vs_rnaframework": scatter(ax["rf"], "rnaframework", "RNA Framework", RF),
        "vs_shapemapper": scatter(ax["sm"], "shapemapper", "ShapeMapper 2", SM)}
ax["leg"].axis("off")
# tools as lines, as in panel a, so their legend does not reuse the dataset marker shapes of panel b
l1 = ax["leg"].legend(handles=[Line2D([], [], color=col, lw=1.6, label=lab) for _, lab, col, _ in TOOLS],
                      loc="upper left", bbox_to_anchor=(0, 1.0), title="tool", title_fontsize=6, frameon=False, fontsize=6,
                      handletextpad=0.4, alignment="left")
ax["leg"].add_artist(l1)
ax["leg"].legend(handles=[Line2D([], [], marker=mk, ls="", mec=MUTED, mfc=MUTED, ms=4.5, label=f"{ds}  {DSNAME[ds]}") for ds, mk in SHAPE.items()],
                 loc="upper left", bbox_to_anchor=(0, 0.5), title="dataset (b)", title_fontsize=6, frameon=False, fontsize=6,
                 handletextpad=0.4, alignment="left")
fig.canvas.draw()
letter(fig, left_edge(fig, ax["roc"]), ax["roc"], "a")
letter(fig, left_edge(fig, ax["rf"]), ax["rf"], "b")
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(HERE, f"accuracy.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
json.dump(data, open(os.path.join(HERE, "accuracy_data.json"), "w"), indent=1, default=str)
