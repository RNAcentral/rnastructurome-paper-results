#!/usr/bin/env python3
# Supplementary Fig. S2: a published NAI and DMS slope/intercept, b per-dataset mFMI of whole-transcript refolds at the published and new setting; reads jackknife/refolds/fixed_per_dataset.tsv, writes fold_defaults.png/pdf and fold_defaults_data.tsv
import glob, os
import numpy as np
import pandas as pd
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

HERE = os.path.dirname(os.path.abspath(__file__))
FIXED = os.path.join(HERE, "..", "jackknife", "refolds", "fixed_per_dataset.tsv")
META = os.path.join(REPO, "data/metadata")
INK, MUTED, GRID = "#0b0b0b", "#6f6e69", "#e4e3df"
# chemistry: (colour, old default, new default)
PANELS = {"NAI": ("#D55E00", (2.2, -0.8), (2.2, -0.6)), "DMS": ("#0072B2", (4.6, -2.0), (3.0, -0.6))}
# published settings (jackknife/REPORT.md, Table 2): chemistry, slope, intercept, fitted on, source
PUBLISHED = [("NAI", "2.2", "−0.8", "E. coli 16S and 23S rRNA (CRW), in vivo SHAPE-MaP", "Marinus et al. 2021, Nucleic Acids Res. 49:e34"),
             ("DMS", "4.6", "−2", "Human 28S rRNA, DMS-MaPseq of total RNA", "Borovská et al. 2026, Nat. Biotechnol.")]
SAME = 0.005
SHORT = {"Saccharomyces cerevisiae": "S. cerevisiae", "Escherichia coli": "E. coli", "Homo sapiens": "H. sapiens",
         "Porcine epidemic diarrhea virus": "PEDV", "Influenza A virus": "Influenza A", "Yellow fever virus": "Yellow fever",
         "West Nile virus": "West Nile virus", "Dengue virus": "Dengue virus", "Zika virus": "Zika virus", "Murine norovirus": "Murine norovirus",
         "Human immunodeficiency virus 1": "HIV-1", "HIV": "HIV-1", "Human immunodeficiency virus": "HIV-1", "Severe acute respiratory syndrome coronavirus 2": "SARS-CoV-2"}
ITALIC = {"S. cerevisiae", "E. coli", "H. sapiens"}
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK, "axes.linewidth": 0.6,
                     "pdf.fonttype": 42})


def setting(s, i):
    return f"{s:.1f} / {0.0 if i == 0 else i:g}".replace("-", "−")


meta = {}
for f in glob.glob(f"{META}/[DS]*/rnastruct*.yaml"):
    y = yaml.safe_load(open(f))
    if y and "dataset_id" in y:
        meta[y["dataset_id"]] = y["organism"]["scientific_name"]

fx = pd.read_csv(FIXED, sep="\t")
rows = []
for chem, (_, _, (s, i)) in PANELS.items():
    rows.append(fx[(fx.chem == chem) & np.isclose(fx.slope, s) & np.isclose(fx.intercept, i)])
res = pd.concat(rows)
res.to_csv(os.path.join(HERE, "fold_defaults_data.tsv"), sep="\t", index=False)

n_rows = max((res.chem == c).sum() for c in PANELS)
H_B = 0.19 * n_rows + 1.55
H_A = 0.75
H = H_B + H_A
fig, axes = plt.subplots(1, 2, figsize=(7.2, H))
# panel a: the published settings as a small table across the top
tab = fig.add_axes([0.0, 1 - H_A / H, 1.0, H_A / H])
tab.axis("off")
COLS = [(0.04, "Chemistry"), (0.13, "Slope"), (0.20, "Intercept"), (0.29, "Fitted on"), (0.64, "Source")]
ROW_Y = [0.62, 0.38, 0.14]
for x, h in COLS:
    tab.text(x, ROW_Y[0], h, fontsize=6.5, fontweight="bold", color=INK, va="center", transform=tab.transAxes)
tab.plot([0.04, 0.96], [ROW_Y[0] - 0.12] * 2, color=MUTED, lw=0.5, transform=tab.transAxes)
for y, row in zip(ROW_Y[1:], PUBLISHED):
    for (x, _), v in zip(COLS, row):
        v = v.replace("E. coli", "$\\it{E.~coli}$")
        tab.text(x, y, v, fontsize=6.5, color=INK, va="center", transform=tab.transAxes)
tab.text(0.0, 0.98, "a", fontsize=9, fontweight="bold", va="top", transform=tab.transAxes)
tab.text(0.04, 0.98, "Published slope / intercept (the pipeline's defaults before version 2.0.0)", fontsize=6.5, color=INK, va="top", transform=tab.transAxes)
for ax, (chem, (col, old, new)) in zip(axes, PANELS.items()):
    r = res[res.chem == chem].sort_values("default", ascending=False).reset_index(drop=True)
    for yy, row in r.iterrows():
        ax.axhline(yy, color=GRID, lw=0.4, zorder=0)
        ax.plot([row["default"], row.new], [yy, yy], color=col, lw=1.6, alpha=0.45, zorder=1, solid_capstyle="round")
        ax.scatter(row["default"], yy, s=20, facecolor="white", edgecolor=col, linewidth=1.1, zorder=3)
        ax.scatter(row.new, yy, s=20, marker="D", color=col, zorder=4)
        ax.text(1.035, yy, "0.000" if abs(row.delta) < 5e-4 else f"{row.delta:+.3f}", va="center", ha="left", fontsize=5.8, color=MUTED, clip_on=False)
    labels = []
    for d, n in zip(r.dataset, r.n):
        org = SHORT.get(meta.get(d, d), meta.get(d, d))
        org = f"$\\it{{{org.replace(' ', '~')}}}$" if org in ITALIC else org
        labels.append(f"{d[-5:]}  {org}  ({n})")
    ax.set_yticks(range(len(r)))
    ax.set_yticklabels(labels, fontsize=6.3)
    ax.set_ylim(n_rows - 0.5, -0.6)
    ax.set_xlim(0.55, 1.02)
    ax.set_xticks([0.6, 0.7, 0.8, 0.9, 1.0])
    ax.grid(axis="x", color=GRID, lw=0.4, zorder=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(axis="y", length=0)
    d = r.delta
    ax.set_title(f"{chem}: {setting(*old)} → {setting(*new)}\n{len(r)} datasets, {int(r.n.sum())} structures; mean mFMI {r['default'].mean():.3f} → {r.new.mean():.3f}\n"
                 f"{(d > SAME).sum()} better, {(d.abs() <= SAME).sum()} same, {(d < -SAME).sum()} worse",
                 fontsize=6.5, color=INK, loc="left")
    ax.set_xlabel("mFMI, refolded whole transcript vs reference")
    h = [Line2D([], [], marker="o", ls="", mfc="white", mec=col, label=f"published {setting(*old)}", markersize=4.5),
         Line2D([], [], marker="D", ls="", color=col, label=f"new default {setting(*new)}", markersize=4)]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(0, 1.0 + 0.95 / H_B), frameon=False, fontsize=6, handletextpad=0.3, borderaxespad=0, ncol=2, columnspacing=1.2)
    print(f"{chem} {setting(*new)}: {len(r)} datasets, {int(r.n.sum())} structures, mean {r['default'].mean():.3f} -> {r.new.mean():.3f} "
          f"(mean change {d.mean():+.3f}); better {(d > SAME).sum()}, same {(d.abs() <= SAME).sum()}, worse {(d < -SAME).sum()}")
fig.text(0.01, 0.01, f"Structures with rf-eval AUROC ≥ 0.7; number per dataset in brackets. Same: change within ±{SAME}.",
         fontsize=5.8, color=MUTED)
fig.subplots_adjust(left=0.17, right=0.93, top=1 - (H_A + 0.95) / H, bottom=0.55 / H, wspace=0.95)
fig.text(0.0, 1 - (H_A + 0.12) / H, "b", fontsize=9, fontweight="bold", va="top")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(HERE, f"fold_defaults.{ext}"), dpi=300, bbox_inches="tight", pad_inches=0.06)
