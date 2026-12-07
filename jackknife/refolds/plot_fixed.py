#!/usr/bin/env python3
# Per-dataset mFMI of whole-transcript refolds at the chemical default and at each candidate DMS / NAI setting, references with AUROC >= 0.7; writes fixed_{dms,nai}.png and fixed_per_dataset.tsv
import glob
import os
import numpy as np
import pandas as pd
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

HERE = os.path.dirname(os.path.abspath(__file__))
JK = os.path.dirname(HERE)
META = os.path.join(REPO, "data/metadata")
INK, MUTED, GRID = "#0b0b0b", "#6f6e69", "#e4e3df"
CHEM_COL = {"DMS": "#0072B2", "NAI": "#D55E00"}
SHORT = {"Saccharomyces cerevisiae": "S. cerevisiae", "Escherichia coli": "E. coli", "Homo sapiens": "H. sapiens",
         "Porcine epidemic diarrhea virus": "PEDV", "Influenza A virus": "Influenza A", "Yellow fever virus": "Yellow fever",
         "West Nile virus": "West Nile", "Dengue virus": "Dengue", "Zika virus": "Zika",
         "Human immunodeficiency virus 1": "HIV-1", "Severe acute respiratory syndrome coronavirus 2": "SARS-CoV-2"}
PANELS = {"DMS": ((4.6, -2.0), [(3.0, -0.6), (2.0, -0.2), (4.6, -0.8)]),
          "NAI": ((2.2, -0.8), [(2.2, -0.6), (0.8, 0.0)])}
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK, "axes.linewidth": 0.6,
                     "pdf.fonttype": 42})


def fmt(x):
    return f"{0.0 if round(x, 3) == 0 else x:g}".replace("-", "−")


def fmt_slope(x):
    return f"{x:.1f}"


meta = {}
for f in glob.glob(f"{META}/[DS]*/rnastruct*.yaml"):
    y = yaml.safe_load(open(f))
    if y and "dataset_id" in y:
        meta[y["dataset_id"]] = y
sc = pd.read_csv(os.path.join(HERE, "scores.tsv"), sep="\t")
sc["s"], sc["i"] = sc.slope.round(3), sc.intercept.round(3).replace(-0.0, 0.0)
sc = sc.drop_duplicates(["dataset", "group", "structure", "s", "i"]).set_index(["dataset", "group", "structure", "s", "i"]).mfmi_strict
ds = pd.read_csv(os.path.join(JK, "..", "datasets.tsv"), sep="\t").set_index("dataset")
tasks = pd.read_csv(os.path.join(JK, "tasks_all.tsv"), sep="\t")
tasks = tasks[tasks.dataset.isin(ds.index[ds.in_paper == "yes"]) & (tasks.coverage_readable.fillna(0) >= 0.7) & (tasks.auroc >= 0.7)]

out = []
for chem, ((s0, i0), settings) in PANELS.items():
    u = tasks[tasks.dataset.map(ds.chemical) == chem]
    for s, i in settings:
        rows = []
        for r in u.itertuples():
            k0, k1 = (r.dataset, r.group, r.structure, s0, i0), (r.dataset, r.group, r.structure, s, i)
            if k0 in sc.index and k1 in sc.index:
                rows.append((r.dataset, sc[k0], sc[k1]))
        x = pd.DataFrame(rows, columns=["dataset", "default", "new"]).groupby("dataset").agg(default=("default", "mean"), new=("new", "mean"), n=("new", "size")).reset_index()
        out.append(x.assign(chem=chem, slope=s, intercept=i))
res = pd.concat(out)
res["delta"] = res.new - res["default"]
res.to_csv(os.path.join(HERE, "fixed_per_dataset.tsv"), sep="\t", index=False)

for chem, ((s0, i0), settings) in PANELS.items():
    r = res[res.chem == chem]
    first = r[(r.slope == settings[0][0]) & (r.intercept == settings[0][1])].sort_values("default", ascending=False)
    order = list(first.dataset)
    labels = [f"{d[-5:]}  {SHORT.get(meta[d]['organism']['scientific_name'], meta[d]['organism']['scientific_name'])}  (n={n})" for d, n in zip(first.dataset, first.n)]
    H = 0.2 * len(order) + 1.25
    W = max(1.75 * len(settings) + 1.5, 5.0)
    fig, axes = plt.subplots(1, len(settings), figsize=(W, H), sharey=True, squeeze=False)
    axes = axes[0]
    col = CHEM_COL[chem]
    lo = min(r["default"].min(), r.new.min())
    for ax, (s, i) in zip(axes, settings):
        x = r[(r.slope == s) & (r.intercept == i)].set_index("dataset").loc[order]
        for yy, row in enumerate(x.itertuples()):
            ax.axhline(yy, color=GRID, lw=0.4, zorder=0)
            ax.plot([row.default, row.new], [yy, yy], color=col, lw=1.6, alpha=0.45, zorder=1, solid_capstyle="round")
            ax.scatter(row.default, yy, s=22, facecolor="white", edgecolor=col, linewidth=1.1, zorder=3)
            ax.scatter(row.new, yy, s=22, marker="D", color=col, zorder=4)
            ax.text(1.04, yy, f"{row.delta:+.3f}", va="center", ha="left", fontsize=5.8, color=MUTED, clip_on=False)
        d = x.delta
        ax.set_title(f"{fmt_slope(s)} / {fmt(i)}\nmean {d.mean():+.3f}; {(d > 0.005).sum()} better, {(d.abs() <= 0.005).sum()} same, {(d < -0.005).sum()} worse",
                     fontsize=6.3, color=INK, loc="left")
        ax.set_xlim(max(0, np.floor(lo * 10) / 10 - 0.02), 1.02)
        ax.set_ylim(len(order) - 0.5, -0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(range(len(order)))
    axes[0].set_yticklabels(labels, fontsize=6.3)
    fig.supxlabel("mFMI vs reference structures, whole transcripts refolded (higher = fold closer to the reference)", fontsize=6.5, y=0.02)
    h = [Line2D([], [], marker="o", ls="", mfc="white", mec=col, label=f"current default {fmt_slope(s0)} / {fmt(i0)}", markersize=4.5),
         Line2D([], [], marker="D", ls="", color=col, label="new setting (column title)", markersize=4)]
    fig.suptitle(f"{chem}: whole transcripts refolded, references with rf-eval AUROC ≥ 0.7", x=0.01, y=1 - 0.06 / H, ha="left", va="top", fontsize=7.5, fontweight="bold")
    fig.legend(handles=h, loc="upper left", ncol=2, frameon=False, fontsize=6.3, handletextpad=0.3, bbox_to_anchor=(0.01, 1 - 0.24 / H))
    fig.subplots_adjust(left=1.45 / W, right=1 - (0.5 + W - (1.75 * len(settings) + 1.5)) / W, top=1 - 0.78 / H, bottom=0.42 / H, wspace=0.35)
    fig.savefig(os.path.join(HERE, f"fixed_{chem.lower()}.png"), dpi=300)
    plt.close(fig)
    print(chem, r.groupby(["slope", "intercept"]).agg(default=("default", "mean"), new=("new", "mean"), datasets=("dataset", "size")).round(3).to_string())
