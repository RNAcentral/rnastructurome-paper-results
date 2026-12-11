#!/usr/bin/env python3
# rf-eval overview (../rfeval): AUROC of every scored structure per release-28 dataset, and the share beating its rotation baseline; writes rfeval_all.png/pdf and rfeval_all_data.tsv
import glob, os, re
import numpy as np
import pandas as pd
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = REPO
RES = f"{ROOT}/shared/data/release28"
META = f"{ROOT}/shared/data/metadata"
INK, MUTED, GRID = "#0b0b0b", "#6f6e69", "#e4e3df"
COL = {"DMS": "#0072B2", "SHAPE (NAI, 1M7, 5NIA)": "#D55E00", "2A3": "#009E73"}
FAILED_COL = "#9a9992"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 8,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": INK, "axes.linewidth": 0.6, "pdf.fonttype": 42})

# superseded alternative routes; the plain id holds the current run
SKIP = {"rnastruct00035_genome_route", "rnastruct00036_genome_route", "rnastruct00100_genome_route", "rnastruct00038"}
SHORT = {"Saccharomyces cerevisiae": "S. cerevisiae", "Escherichia coli": "E. coli", "Homo sapiens": "H. sapiens",
         "Porcine epidemic diarrhea virus": "PEDV", "Murine norovirus": "Murine norovirus", "Influenza A virus": "Influenza A",
         "Yellow fever virus": "Yellow fever", "West Nile virus": "West Nile", "Dengue virus": "Dengue", "Zika virus": "Zika",
         "Rotavirus A": "Rotavirus A", "Methanosarcina acetivorans": "M. acetivorans"}

meta = {}
for f in glob.glob(f"{META}/[DS]*/rnastruct*.yaml"):
    y = yaml.safe_load(open(f))
    if y and "dataset_id" in y:
        meta[y["dataset_id"]] = y

rows = []
for f in glob.glob(os.path.join(HERE, "rfeval", "*", "eval", "*", "*.metrics.tsv")):
    ds = f.split("/")[-4]
    if ds in SKIP:
        continue
    d = pd.read_csv(f, sep="\t")
    d["ds"] = ds[:14]
    d["group"] = re.sub(r"_\d+$", "", f.split("/")[-2])
    rows.append(d)
raw = pd.concat(rows)
# the paper's datasets, one list for every figure (../datasets.tsv)
PAPER = pd.read_csv(os.path.join(HERE, "..", "datasets.tsv"), sep="\t").query("in_paper == 'yes'").dataset
raw = raw[raw.ds.isin(set(PAPER))]
# groups dropped from the metadata after failing QC whose old outputs are still in the local copy
DROPPED = {("rnastruct00071", "Methanosarcina_acetivorans_grown_on_acetate")}
raw = raw[[(d, g) not in DROPPED for d, g in zip(raw.ds, raw.group)]]
# datasets with many Rfam copies per family keep one best-covered copy per family (pick_best_copy.py)
PRUNED = {}
for f in glob.glob(os.path.join(HERE, "best_copy_*.tsv")):  # written by pick_best_copy.py
    PRUNED["rnastruct" + os.path.basename(f)[-9:-4]] = set(pd.read_csv(f, sep="\t").structure)
raw = raw[[(ds not in PRUNED) or (sid in PRUNED[ds]) for ds, sid in zip(raw.ds, raw.structure)]]
# U snRNAs pair with other RNAs and 7SK switches between folds in the cell, which a single-molecule Rfam structure cannot describe, so they are left out
EXCLUDED_FAMILIES = {"U1_snRNA", "U2_snRNA", "U4_snRNA", "U5_snRNA", "U6_snRNA", "7SK_RNA"}
raw = raw[~raw.structure.str.split("__").str[-1].isin(EXCLUDED_FAMILIES)]
# like with like: a structure counts only where our profile covers >= MIN_COV of its probe-readable bases in every replicate that has it
import json, sys
sys.path.insert(0, os.path.join(HERE, "..", "lib"))
from common import replicate_coverage
MIN_COV = 0.7


def struct_coverage(ds, group, sid):
    return replicate_coverage(ds, group, sid, RES)


keys = raw[["ds", "group", "structure"]].drop_duplicates()
cov = {k: struct_coverage(*k) for k in keys.itertuples(index=False, name=None)}
n0 = len(keys)
# per-replicate coverage of every unit, before any filter, for claim 1 and claim 2 to apply the same rule
pd.DataFrame([(*k, v) for k, v in cov.items()], columns=["ds", "group", "structure", "cov_min_rep"]).to_csv(os.path.join(HERE, "rfeval_coverage.tsv"), sep="\t", index=False)
raw = raw[[cov[k] >= MIN_COV for k in zip(raw.ds, raw.group, raw.structure)]]
print(f"coverage >= {MIN_COV}: {raw[['ds', 'group', 'structure']].drop_duplicates().shape[0]} of {n0} structure x condition units kept")
# average replicates so each structure counts once per condition group
st = raw.groupby(["ds", "group", "structure"], as_index=False).agg(auroc=("auroc", "mean"), base=("auroc_baseline_mean", "mean"),
                                                                  sd=("auroc_baseline_sd", "mean"), n_rep=("auroc", "size"))
st["beats"] = st.auroc > st.base + 2 * st.sd
st["delta"] = st.auroc - st.base


def chem(c):
    return "DMS" if c == "DMS" else "2A3" if c == "2A3" else "SHAPE (NAI, 1M7, 5NIA)"


info = []
for ds, g in st.groupby("ds"):
    y = meta[ds]
    comment = str(y.get("comment") or "")
    org = y["organism"]["scientific_name"]
    ctx = "+".join(c.replace("in_", "").replace("_", " ") for c in y["experiment"]["context"] if c != "denatured")
    info.append(dict(ds=ds, n=len(g), median=g.auroc.median(), frac=g.beats.mean(), mdelta=g.delta.median(),
                     failed=comment.startswith(("failed QC", "skip")), chem=chem(y["experiment"]["chemical"]),
                     label=f"{ds[-5:]}  {SHORT.get(org, org)}, {y['experiment']['chemical']}, {ctx}"))
info = pd.DataFrame(info)
info.drop(columns="label").to_csv(os.path.join(HERE, "rfeval_all_data.tsv"), sep="\t", index=False)
st.to_csv(os.path.join(HERE, "rfeval_all_structures.tsv"), sep="\t", index=False)

passed = info[~info.failed].sort_values("median", ascending=False)
failed = info[info.failed].sort_values("median", ascending=False)
order = list(passed.ds) + list(failed.ds)
ypos = {ds: i for i, ds in enumerate(order)}
ypos = {ds: i + (0.8 if ds in set(failed.ds) else 0) for ds, i in ypos.items()}

fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.4, 8.6), sharey=True, gridspec_kw=dict(width_ratios=[3.1, 1], wspace=0.04))
rng = np.random.default_rng(1)
for _, r in info.iterrows():
    g = st[st.ds == r.ds]
    y = ypos[r.ds]
    col = FAILED_COL if r.failed else COL[r.chem]
    yy = y + rng.uniform(-0.28, 0.28, len(g))
    ax.scatter(g.auroc, yy, s=7 if len(g) > 60 else 11, facecolor="none" if r.failed else col, edgecolor=col,
               alpha=0.55 if len(g) > 60 else 0.9, linewidth=0.5, zorder=3)
    ax.plot([r["median"]] * 2, [y - 0.38, y + 0.38], color=INK, lw=1.4, zorder=4, solid_capstyle="butt")
    bx.barh(y, r.frac * 100, height=0.62, color="none" if r.failed else col, edgecolor=col, linewidth=0.7, zorder=3)
    bx.text(104, y, f"{r.frac * 100:.0f}%  (n={r.n})", va="center", ha="left", fontsize=6, color=MUTED)

ax.axvline(0.5, color=MUTED, lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.text(0.5, -1.15, "chance", ha="center", va="bottom", fontsize=6, color=MUTED)
ax.set_xlim(0.15, 1.02)
ax.set_xlabel("AUROC vs reference structure (dot = structure, bar = median)")
labels = dict(zip(info.ds, info.label))
ax.set_yticks(list(ypos.values()))
ax.set_yticklabels([labels[d] for d in ypos], fontsize=6.3)
for t, d in zip(ax.get_yticklabels(), ypos):
    t.set_color(MUTED if d in set(failed.ds) else INK)
ax.set_ylim(max(ypos.values()) + 0.8, -1.4)
for y in ypos.values():
    ax.axhline(y, color=GRID, lw=0.4, zorder=0)
if len(failed):
    sep = (max(ypos[d] for d in passed.ds) + min(ypos[d] for d in failed.ds)) / 2
    ax.axhline(sep, color=MUTED, lw=0.6)
    ax.text(0.155, sep - 0.12, "failed QC: shown for reference only", va="bottom", fontsize=6, color=MUTED, style="italic")
bx.set_xlim(0, 100)
bx.set_xlabel("% above baseline + 2 SD")
bx.set_xticks([0, 50, 100])
for a in (ax, bx):
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
    a.tick_params(axis="y", length=0)
bx.spines["left"].set_visible(False)
bx.axvline(0, color=MUTED, lw=0.6)

h = [Line2D([], [], marker="o", ls="", color=c, label=k, markersize=4) for k, c in COL.items()]
if len(failed):
    h.append(Line2D([], [], marker="o", ls="", mfc="none", mec=FAILED_COL, label="failed QC", markersize=4))
ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, 0.97), frameon=False, fontsize=6.5, handletextpad=0.3, title="probing chemical", title_fontsize=6.5)

p = passed
n_struct = int(p.n.sum())
fig.suptitle(f"rf-eval, {len(p)} release-28 datasets that passed QC (median of dataset medians: AUROC {p['median'].median():.2f})", x=0.01, ha="left", fontsize=8, y=0.995)
fig.text(0.01, 0.005, "One best-covered copy per Rfam family for " + ", ".join(sorted(d[-5:] for d in PRUNED if d in set(info.ds))) + f"; structures with < {MIN_COV:.0%} of probe-readable bases measured left out; n counts structures x conditions.", fontsize=6, color=MUTED)
fig.subplots_adjust(left=0.30, right=0.84, top=0.95, bottom=0.075)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(HERE, f"rfeval_all.{ext}"), dpi=300)
print(passed[["ds", "n", "median", "frac", "mdelta"]].round(3).to_string(index=False))
print("pooled passed: structures", n_struct, "median", round(st[st.ds.isin(p.ds)].auroc.median(), 3),
      "frac beating baseline", round(st[st.ds.isin(p.ds)].beats.mean(), 3))
print(failed[["ds", "n", "median", "frac"]].round(3).to_string(index=False))
