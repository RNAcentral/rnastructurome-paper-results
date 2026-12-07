#!/usr/bin/env python3
# Supplementary Figs. S1 (outputs.png: real outputs for human 7SL RNA, 00063) and S3 (accuracy.png: accuracy against standalone tools); reads benchmark/pairs.tsv, scores.tsv and outputs_example/ (made by outputs_example/make.sh)
import csv, glob, json, os, re, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "..", "benchmark")
sys.path.insert(0, os.path.join(HERE, "..", "lib"))
from common import paired_mask, read_db, read_xml
import yaml
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

PIPE_RES = os.path.join(REPO, "data/release28")
REFS = os.path.join(REPO, "data/references")
PIPE, RF, SM, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#0b0b0b", "#6f6e69", "#e4e3df"
TOOLS = [("pipeline", "this pipeline", PIPE, "o"), ("rnaframework", "RNA Framework", RF, "s"), ("shapemapper", "ShapeMapper 2", SM, "D")]
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 8,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.linewidth": 0.6, "pdf.fonttype": 42})

# accuracy datasets
SHAPE = {"00025": "o", "00140": "D", "00035": "s"}
DSNAME = {"00025": "SARS-CoV-2, NAI in vitro", "00140": "$\\it{E.\\,coli}$, DMS", "00035": "$\\it{S.\\,cerevisiae}$, DMS in vivo"}
QC_MIN = 0.5
# ROC example: yeast 18S rRNA in vivo, A and C only; the longest structure all three tools measure at >= 70% in every replicate
ROC = ("rnastruct00035", "BY4741", "URS00005F2C2D_559292", 1, 1800, "URS00005F2C2D_559292__18S_rRNA", "saccharomyces_cerevisiae/rfeval/small_rna.db")

sc = pd.read_csv(os.path.join(BENCH, "scores.tsv"), sep="\t")
pairs = pd.read_csv(os.path.join(BENCH, "pairs.tsv"), sep="\t")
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
        return read_xml(f"{BENCH}/results/rnaframework/{ds}/{label}/{rec}.xml")[2]
    lines = open(f"{BENCH}/results/shapemapper/{ds}/{label}/{label}_{rec}_profile.txt").read().splitlines()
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
    # AUROC of both tools over the positions both report, so the two are compared on the same bases without a coverage rule
    d = pairs[(pairs.other == other) & pairs.ds.isin(SHAPE)].dropna(subset=["auroc_pipeline", "auroc_other"])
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
    ax.set_ylabel("AUROC, this pipeline")
    ax.set_title(f"vs {label}", loc="left", fontsize=7, color=INK)
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    tidy(ax)
    return {"n": int(len(d)), "median_diff": float(diff.median()), "min_diff": float(diff.min()), "max_diff": float(diff.max()),
            "pipeline_higher": int((diff > 0).sum()), "within_0.02": int((diff.abs() <= 0.02).sum()),
            "rows": d.assign(diff=diff)[["ds", "group", "structure", "n_common", "auroc_pipeline", "auroc_other", "diff"]].to_dict("records"),
            "by_dataset": {ds: float((d[d.ds == ds].auroc_pipeline - d[d.ds == ds].auroc_other).median()) for ds in SHAPE if (d.ds == ds).any()}}


META = os.path.join(REPO, "data/metadata")
def stop_counts():
    # curated datasets, those run to date (pipeline results folder or a recorded QC stop), and why curated ones were stopped, from each dataset's metadata comment
    why = {"no biological replicates": 0, "replicate correlation < 0.5": 0, "read depth < 100x": 0}
    curated, stopped, left_out, organisms = set(), set(), set(), {}
    for f in sorted(glob.glob(f"{META}/DMS/*.yaml") + glob.glob(f"{META}/SHAPE/*.yaml")):
        ds = os.path.basename(f)[9:14]
        y = yaml.safe_load(open(f)) or {}
        c = y.get("comment") or ""
        curated.add(ds)
        organisms[ds] = (y.get("organism") or {}).get("scientific_name")
        low = c.lower()
        if low.startswith("skip") or (low.startswith("failed qc") and "skip" in low[:30]):
            left_out.add(ds)
        elif low.startswith("failed qc"):
            stopped.add(ds)
            for k, word in (("no biological replicates", "no biological replicates"), ("replicate correlation < 0.5", "correlation"), ("read depth < 100x", "read depth")):
                if word in low:
                    why[k] += 1
                    break
    has_results = {d[9:14] for d in os.listdir(PIPE_RES) if re.match(r"rnastruct\d{5}", d)}
    run = (has_results | stopped) - left_out
    # completed: the last run has no failed or aborted task, wrote its MultiQC report and has at least one transcript profile
    done, transcripts, species = [], set(), set()
    for ds in sorted(run - stopped):
        p = f"{PIPE_RES}/rnastruct{ds}"
        traces = sorted(glob.glob(f"{p}/pipeline_info/execution_trace_*.txt"))
        bad = sum(1 for r in csv.DictReader(open(traces[-1]), delimiter="\t") if r["status"] not in ("COMPLETED", "CACHED")) if traces else 1
        ids = {os.path.basename(x)[:-4] for x in glob.glob(f"{p}/norm/*/xml/*.xml")}
        if traces and not bad and os.path.exists(f"{p}/multiqc/multiqc_report.html") and ids:
            done.append(ds)
            transcripts |= {(ds, i) for i in ids}
            species.add(organisms[ds])
    return {"curated": len(curated), "run": len(run), "stopped": len(stopped), "completed": len(done), "not_completed": sorted(run - stopped - set(done)),
            "transcripts_with_profile": len(transcripts), "transcripts_distinct_ids": len({i for _, i in transcripts}), "species": len(species), "left_out": sorted(left_out), **why}


# output example: human 7SL RNA (RN7SL1) from 00063, DMS in vivo; R2DT draws it and 81% of its A/C positions have a value
EX = "URS000024083D_9606.831468"
OUT = os.path.join(HERE, "outputs_example")
G63 = f"{PIPE_RES}/rnastruct00063/fold/HEK293"


def trim(img, pad=6):
    # crop white margins from a rendered image
    rgb = img[..., :3]
    keep = np.where((rgb < 0.97).any(axis=2))
    y0, y1, x0, x1 = keep[0].min(), keep[0].max(), keep[1].min(), keep[1].max()
    return img[max(y0 - pad, 0):y1 + pad, max(x0 - pad, 0):x1 + pad]


def thicken(img, r):
    # grow dark and coloured pixels by r pixels (minimum over a square window), so hairline strokes survive downsampling
    out = img.copy()
    for dy in range(-r, r + 1):
        for dx in range(-r, r + 1):
            out[..., :3] = np.minimum(out[..., :3], np.roll(np.roll(img[..., :3], dy, 0), dx, 1))
    return out


def panel_image(ax, name, title, grow=0):
    img = trim(plt.imread(os.path.join(OUT, name)))
    if grow:
        img = thicken(img, grow)
    ax.imshow(img, interpolation="lanczos")
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, loc="left", fontsize=6.5, color=INK)
    ax.set_anchor("NW")
    return {"file": name, "pixels": list(img.shape[:2])}


# IGV snapshot of the transcript-coordinate tracks: rows and columns of the data panel, and the tracks it shows (pixel rows in the snapshot)
IGV_ROWS, IGV_COLS = (62, 478), (171, 1359)
IGV_TRACKS = [(98, "position in the transcript (nt)"), (166, "reactivity (BigWig)"), (225, "Shannon entropy (BigWig)"), (330, "base pairs, rf-fold (.bp)"), (470, "sequence")]
IGV_LABEL_W = 400


def panel_igv(ax):
    img = plt.imread(os.path.join(OUT, "igv_7SL.png"))[IGV_ROWS[0]:IGV_ROWS[1], IGV_COLS[0]:IGV_COLS[1]]
    h, w = img.shape[:2]
    ax.imshow(img, interpolation="lanczos", extent=[IGV_LABEL_W, IGV_LABEL_W + w, h, 0])
    ax.set_xlim(0, IGV_LABEL_W + w)
    ax.set_ylim(h, 0)
    ax.set_aspect("equal")
    ax.set_anchor("NW")
    ax.axis("off")
    for y, lab in IGV_TRACKS:
        ax.text(0, y - IGV_ROWS[0], lab, ha="left", va="center", fontsize=6, color=INK)
    return {"file": "igv_7SL.png", "rows": IGV_ROWS, "cols": IGV_COLS}


def panel_rdat(ax, fig):
    import textwrap
    # the record's RDAT file line by line (key, tab, value), values wrapped under the value column; REACTIVITY and REACTIVITY_ERROR show the same first positions
    ax.axis("off")
    ax.add_patch(FancyBboxPatch((0.0, 0.0), 1.0, 1.0, boxstyle="round,pad=0,rounding_size=0.015", transform=ax.transAxes, fc="#f7f6f3", ec=MUTED, lw=0.5))
    lines = [l.rstrip("\n").split("\t", 1) for l in open(f"{G63}/rdat/{EX}.rdat")]
    # show the URS identifier without the pipeline's record suffix after the dot
    lines = [[k, v.split(".")[0]] if k == "NAME" else [k, v] for k, v in lines]
    FS = 4.4
    W = int(ax.get_position().width * fig.get_figwidth() * 72 * 0.94 / (0.602 * FS))
    K = max(len(k) for k, _ in lines) + 1
    V = W - K
    NVAL = 90
    rows = []
    for k, v in lines:
        if k.startswith("REACTIVITY"):
            vals = v.split()
            v = " ".join(vals[:NVAL]) + (" …" if len(vals) > NVAL else "")
        chunks = textwrap.wrap(v, V, break_long_words=True, break_on_hyphens=False) or [""]
        rows.append(k.ljust(K) + chunks[0])
        rows += [" " * K + c for c in chunks[1:]]
    step = 0.95 / (len(rows) + 0.5)
    for i, r in enumerate(rows):
        ax.text(0.03, 0.975 - i * step, r, family="DejaVu Sans Mono", fontsize=FS, color=INK, va="top", transform=ax.transAxes)
    ax.set_title("RDAT file", loc="left", fontsize=6.5, color=INK)
    return {"lines": [k for k, _ in lines], "values_shown": NVAL}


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
data = {"roc_example": panel_roc(ax["roc"]),
        "vs_rnaframework": scatter(ax["rf"], "rnaframework", "RNA Framework", RF),
        "vs_shapemapper": scatter(ax["sm"], "shapemapper", "ShapeMapper 2", SM)}
ax["leg"].axis("off")
l1 = ax["leg"].legend(handles=[Line2D([], [], marker=mk, ls="", mec=col, mfc=col, ms=4.5, label=lab) for _, lab, col, mk in TOOLS],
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

# S1: a IGV tracks, b R2DT and ViennaRNA drawings, c RDAT file
fig = plt.figure(figsize=(7.1, 6.0))
gs = fig.add_gridspec(2, 1, height_ratios=[2.05, 3.2], hspace=0.12, left=0.03, right=0.99, top=0.97, bottom=0.01)
bot = gs[1].subgridspec(1, 3, width_ratios=[0.62, 1.0, 1.95], wspace=0.06)
ax = {"igv": fig.add_subplot(gs[0]), "r2dt": fig.add_subplot(bot[0]), "vienna": fig.add_subplot(bot[1]), "rdat": fig.add_subplot(bot[2])}
data["stop_counts"] = stop_counts()
data["igv"] = panel_igv(ax["igv"])
data["r2dt"] = panel_image(ax["r2dt"], "r2dt_7SL.png", "R2DT drawing (SVG)", grow=3)
data["viennarna"] = panel_image(ax["vienna"], "viennarna_7SL.png", "ViennaRNA drawing (SVG)")
data["rdat"] = panel_rdat(ax["rdat"], fig)
fig.canvas.draw()
x0 = 0.0
letter(fig, x0, ax["igv"], "a")
letter(fig, x0, ax["r2dt"], "b")
xr = ax["rdat"].get_window_extent().transformed(fig.transFigure.inverted()).x0 - 0.025
letter(fig, xr, ax["rdat"], "c")
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(HERE, f"outputs.{ext}"), dpi=300, bbox_inches="tight")
json.dump(data, open(os.path.join(HERE, "fig1_data.json"), "w"), indent=1, default=str)
