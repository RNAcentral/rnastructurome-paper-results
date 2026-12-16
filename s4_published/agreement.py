#!/usr/bin/env python3
# Supplementary Fig. S4: pipeline profiles reproduce published ones; reads each dataset's results.json
import glob, json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "datasets")
sys.path.insert(0, os.path.join(HERE, "..", "shared", "lib"))
from common import paired_mask, replicate_coverage, spearman
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

OURS, PUB, INK, MUTED, GRID = "#2a78d6", "#8c8b86", "#0b0b0b", "#6f6e69", "#e4e3df"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 8,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.linewidth": 0.6, "pdf.fonttype": 42})

# panel a rows: dataset, organism, RNA, chemical, readout, context, published analysis, independent of RNA Framework, group
# 00087 (rRNA-depleted, moved to release 29 on 2026-11-13), 00031 and the datasets that failed QC are left out; 00036 has no published tracks
META = [("00025", "SARS-CoV-2", "genome", "NAI", "MaP", "in vitro", "RNA Framework", False, "viral"),
        ("00028", "SARS-CoV-2", "genome", "DMS", "MaP", "in vitro", "RNA Framework", False, "viral"),
        ("00030", "SARS-CoV-2", "genome, amplicons", "DMS", "MaP", "in vitro", "RNA Framework", False, "viral"),
        ("00072", "SARS-CoV-2 WT", "genome", "NAI", "MaP", "in cells", "ShapeMapper 2", True, "viral"),
        ("00101", "SARS-CoV-2 Alpha", "genome", "NAI", "MaP", "in cells", "ShapeMapper 2", True, "viral"),
        ("00102", "SARS-CoV-2 Beta", "genome", "NAI", "MaP", "in cells", "ShapeMapper 2", True, "viral"),
        ("00103", "SARS-CoV-2 Delta", "genome", "NAI", "MaP", "in cells", "ShapeMapper 2", True, "viral"),
        ("00104", "SARS-CoV-2 Omicron", "genome", "NAI", "MaP", "in cells", "ShapeMapper 2", True, "viral"),
        ("00046", "Dengue virus 1", "genome", "NAI", "MaP", "in virions", "ShapeMapper 1.2", True, "viral"),
        ("00047", "Dengue virus 2", "genome", "NAI", "MaP", "in virions", "ShapeMapper 1.2", True, "viral"),
        ("00048", "Dengue virus 3", "genome", "NAI", "MaP", "in virions", "ShapeMapper 1.2", True, "viral"),
        ("00049", "Dengue virus 4", "genome", "NAI", "MaP", "in virions", "ShapeMapper 1.2", True, "viral"),
        ("00051", "Zika virus MR766", "genome", "NAI", "MaP", "in virions", "ShapeMapper 1.2", True, "viral"),
        ("00052", "Zika virus BeH815744", "genome", "NAI", "MaP", "in virions", "ShapeMapper 1.2", True, "viral"),
        ("00053", "Zika virus H/PF/2013", "genome", "NAI", "MaP", "in virions", "ShapeMapper 1.2", True, "viral"),
        ("00009", "Zika virus MR766", "genome", "NAI-N3", "RT-stop", "in vivo, in vitro", "icSHAPE pipeline", True, "viral"),
        ("00136", "West Nile virus", "genome", "NAI", "MaP", "in cells", "ShapeMapper", True, "viral"),
        ("00075", "Yellow fever 17D", "genome", "2A3", "MaP", "in cells", "RNA Framework", False, "viral"),
        ("00105", "Yellow fever Asibi", "genome", "2A3", "MaP", "in cells", "RNA Framework", False, "viral"),
        ("00106", "Yellow fever Dakar", "genome", "2A3", "MaP", "in cells", "RNA Framework", False, "viral"),
        ("00097", "Murine norovirus", "genome", "2A3", "MaP", "in cells", "ShapeMapper 2", True, "viral"),
        ("00098", "Murine norovirus", "genome", "DMS", "MaP", "in cells", "ShapeMapper 2", True, "viral"),
        ("00014", "Influenza A PR8", "8 segments", "DMS", "MaP", "in cells, in vitro", "RNA Framework", False, "viral"),
        ("00074", "PEDV", "genome", "NAI", "MaP", "in cells", "RNA Framework", False, "viral"),
        ("00119", "HIV-1", "FSE amplicon", "DMS", "MaP", "in cells", "RNA Framework", False, "viral"),
        ("00140", "E. coli", "16S rRNA", "DMS", "MaP", "in vitro, in cell", "ShapeMapper 1.2", True, "rRNA"),
        ("00085", "E. coli", "rRNA", "DMS", "MaP", "in cell", "ShapeMapper 2", True, "rRNA"),
        ("00099", "E. coli", "rRNA", "DMS", "MaP", "in cell, cell-free", "ShapeMapper 2", True, "rRNA"),
        ("00139", "E. coli", "rRNA, mature and nascent", "DMS", "MaP", "in cell", "ShapeMapper", True, "rRNA"),
        ("00071", "M. acetivorans", "rRNA", "DMS", "RT-stop", "in vivo", "StructureFold2", True, "rRNA"),
        ("00035", "S. cerevisiae", "rRNA", "DMS", "MaP", "in vivo", "authors' pipeline", True, "rRNA"),
        ("00100", "S. cerevisiae", "rRNA", "DMS", "MaP", "in vivo", "authors' pipeline", True, "rRNA"),
        ("00063", "H. sapiens", "rRNA", "DMS", "MaP", "in vivo", "RNA Framework", False, "rRNA"),
        ("00040", "H. sapiens", "small RNAs", "NAI-N3", "MaP", "in vivo, in vitro", "authors' pipeline", True, "small")]
# panel a must list exactly the paper's datasets with a published profile (../shared/datasets.tsv: in_paper and fig2 both yes)
_paper = {l.split("\t")[0][-5:] for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared", "datasets.tsv")) if l.split("\t")[4] == "yes" and l.split("\t")[5] == "yes"}
assert {d[0] for d in META} == _paper, sorted({d[0] for d in META} ^ _paper)
INDEP = {d[0]: d[7] for d in META}
CHEM = {d[0]: (d[3], d[4]) for d in META}
# panel a rows: one per study (datasets from one paper), with the organism group that sets the colour in a and c
STUDIES = [("00025, 00030", "SARS-CoV-2", "NAI, DMS", "in vitro", "RNA Framework", "sars", ["00025", "00030"]),
           ("00028", "SARS-CoV-2", "DMS", "in vitro", "RNA Framework", "sars", ["00028"]),
           ("00072, 00101–04", "SARS-CoV-2, WT, 4 variants", "NAI", "in cells", "ShapeMapper 2", "sars", ["00072", "00101", "00102", "00103", "00104"]),
           ("00046–49, 51–53", "Dengue 1–4, Zika (3 strains)", "NAI", "in virions", "ShapeMapper 1.2", "flavi", ["00046", "00047", "00048", "00049", "00051", "00052", "00053"]),
           ("00009", "Zika virus", "NAI-N3, RT-stop", "in vivo, in vitro", "icSHAPE pipeline", "flavi", ["00009"]),
           ("00136", "West Nile virus", "NAI", "in cells", "ShapeMapper", "flavi", ["00136"]),
           ("00075, 00105–06", "Yellow fever (3 strains)", "2A3", "in cells", "RNA Framework", "flavi", ["00075", "00105", "00106"]),
           ("00097, 00098", "Murine norovirus", "2A3, DMS", "in cells", "ShapeMapper 2", "virus", ["00097", "00098"]),
           ("00014", "Influenza A virus", "DMS", "in cells, in vitro", "RNA Framework", "virus", ["00014"]),
           ("00074", "PEDV", "NAI", "in cells", "RNA Framework", "virus", ["00074"]),
           ("00119", "HIV-1", "DMS", "in cells", "RNA Framework", "virus", ["00119"]),
           ("00140", "E. coli", "DMS", "in vitro, in cell", "ShapeMapper 1.2", "ecoli", ["00140"]),
           ("00085", "E. coli", "DMS", "in cell", "ShapeMapper 2", "ecoli", ["00085"]),
           ("00099", "E. coli", "DMS", "in cell, cell-free", "ShapeMapper 2", "ecoli", ["00099"]),
           ("00139", "E. coli, mature and nascent", "DMS", "in cell", "ShapeMapper", "ecoli", ["00139"]),
           ("00071", "M. acetivorans", "DMS, RT-stop", "in vivo", "StructureFold2", "archaea", ["00071"]),
           ("00035", "S. cerevisiae", "DMS", "in vivo", "authors' pipeline", "yeast", ["00035"]),
           ("00100", "S. cerevisiae", "DMS", "in vivo", "authors' pipeline", "yeast", ["00100"]),
           ("00063", "H. sapiens, rRNA", "DMS", "in vivo", "RNA Framework", "human", ["00063"]),
           ("00040", "H. sapiens, small RNAs", "NAI-N3", "in vivo, in vitro", "authors' pipeline", "human", ["00040"])]
assert sorted(d for st in STUDIES for d in st[6]) == sorted(d[0] for d in META)
GROUP = {d: st[5] for st in STUDIES for d in st[6]}
# Okabe-Ito hues by organism group (warm for viruses, cool for cellular organisms); filled unless published with RNA Framework
GROUPS = {"sars": ("SARS-CoV-2", "#E69F00"), "flavi": ("flaviviruses", "#D55E00"), "virus": ("other viruses", "#CC79A7"),
          "ecoli": ("E. coli", "#0072B2"), "archaea": ("M. acetivorans", "#56B4E9"), "yeast": ("S. cerevisiae", "#009E73"), "human": ("H. sapiens", "#332288")}
ITALIC_ORG = ("E. coli", "S. cerevisiae", "H. sapiens", "M. acetivorans")
def marker(ds):
    return "o"

MIN_COVERED = 0.9
# short labels for the condition groups of the newer rRNA datasets
GROUP_LABEL = {"Escherichia_coli_K12": "in cell", "Escherichia_coli_K12_invitro": "cell-free", "Escherichia_coli_MRE600": "mature",
               "Escherichia_coli_MRE600_4sU_10min": "nascent 4sU 10 min", "Escherichia_coli_MRE600_Rif_30s": "nascent Rif 30 s",
               "Escherichia_coli_MRE600_Rif_1min": "nascent Rif 1 min", "Escherichia_coli_MRE600_Rif_1.5min": "nascent Rif 1.5 min",
               "Escherichia_coli_MRE600_Rif_2.5min": "nascent Rif 2.5 min"}


# structures kept in the pruned rf-eval sets (rnacentral-probing-reference 4d9ce16)
KEEP = set()
for _db in glob.glob(os.path.join(REPO, "shared/data/references/release28/*/rfeval/*.db")):
    KEEP |= {l[1:].split()[0] for l in open(_db) if l.startswith(">")}


def prune(r):
    # drop rf-eval elements (any list of dicts with a "structure" key) whose structure left the sets
    if isinstance(r, dict):
        return {k: prune(v) for k, v in r.items()}
    if isinstance(r, list):
        return [prune(x) for x in r if not (isinstance(x, dict) and "structure" in x and x["structure"] not in KEEP)]
    return r


def load40():
    p = os.path.join(ROOT, "rnastruct00040", "structures.json")
    return prune(json.load(open(p))) if os.path.exists(p) else None


def picks40(r):
    # per class and condition, the structure with values (ours and published) at the most positions, if at least MIN_COVERED of it
    best = {}
    for x in r:
        k = (x["group"], x["cls"])
        if k not in best or x["both_values"] / x["length"] > best[k]["both_values"] / best[k]["length"]:
            best[k] = x
    return [x for x in best.values() if x["both_values"] / x["length"] >= MIN_COVERED]


def load(ds):
    p = os.path.join(ROOT, f"rnastruct{ds}", "results.json")
    return prune(json.load(open(p))) if os.path.exists(p) else None


def finite(x):
    return x is not None and not np.isnan(x)


# panel c compares like with like: both profiles must cover >= MIN_COV_C of the structure's probe-readable bases (00040 has its own MIN_COVERED rule)
MIN_COV_C = 0.7
COV_DROPPED, COV_MISSING = [], []


# our coverage as in rfeval_all and the jackknife: every replicate, from rfeval_coverage.tsv (written by rfeval_all.py after its best-copy and family filters)
REP_COV = pd.read_csv(os.path.join(HERE, "..", "shared", "structures", "rfeval_coverage.tsv"), sep="\t")
NOT_IN_RFEVAL_ALL = []


def rep_coverage(ds, sid, group):
    # lowest per-replicate coverage of the matching unit(s); None when rfeval_all left the structure out (not best copy, excluded family)
    c = REP_COV[(REP_COV.ds == f"rnastruct{ds}") & (REP_COV.structure.str.endswith(sid))]
    if group:
        c = c[c.group.str.lower().str.endswith(group.lower())]
    return float(c.cov_min_rep.min()) if len(c) else None


def covered(ds, name, v, sid=None, group=None):
    co, cp = v.get("cov_ours"), v.get("cov_pub")
    if sid is not None:
        co = rep_coverage(ds, sid, group)
        if co is None:
            NOT_IN_RFEVAL_ALL.append((ds, name))
            return False
    if co is None or cp is None:
        COV_MISSING.append((ds, name))
        return True
    if co >= MIN_COV_C and cp >= MIN_COV_C:
        return True
    COV_DROPPED.append((ds, name, round(co, 2), round(cp, 2)))
    return False


def generic(ds, r, label="", keep=lambda e: True, group=None):
    # rows for the rf-eval elements of one results.json (or one condition of it) that have an AUROC in both profiles
    out = []
    for e in r.get("elements", []):
        if keep(e) and finite(e.get("auroc_ours")) and finite(e.get("auroc_pub")) and covered(ds, f"{label} {e['structure']}".strip(), e, e["structure"], group):
            sid = e["structure"]
            name = (sid.split("__")[-1] if "__" in sid else sid.split("_", 1)[-1]).replace("_ncbi", "").replace("_", " ")
            sp = e.get("spearman")
            out.append((ds, f"{label} {name}".strip(), sp[0] if isinstance(sp, list) else sp, None, None, e["auroc_ours"], e["auroc_pub"]))
    return out


def rows():
    # one row per molecule, condition or structure: (dataset, label, rho ours vs published, rep ours, rep published, AUROC ours, AUROC published)
    out = []
    r = load("00025")
    if r:
        out.append(("00025", "genome", r["ours_mean_vs_pub_merge"][0], r["ours_rep1_vs_rep2"][0], r["pub_rep1_vs_rep2"][0], None, None))
        for e in r["elements"]:
            if not covered("00025", e["structure"], e, e["structure"]):
                continue
            out.append(("00025", e["structure"].split("_", 1)[1].replace("_ncbi", "").replace("_", " "), None, None, None, e["auroc_ours"], e["auroc_pub"]))
    r = load("00140")
    if r:
        for g, lab in (("Escherichia_coli_K-12_invitro", "16S extracted"), ("Escherichia_coli_K-12", "16S in cell"),
                       ("Escherichia_coli_K-12_Rif", "16S in cell, Rif"), ("Escherichia_coli_K-12_Rif_Spc", "16S in cell, Rif+Spc")):
            v = r[g]
            ok = covered("00140", lab, v, "__16S_rRNA", g)
            out.append(("00140", lab, v["spearman_AC"][0], v["ours_rep_AC"], v["pub_rep_AC"], v["auroc_AC_ours"] if ok else None, v["auroc_AC_pub"] if ok else None))
    r = load("00035")
    if r:
        for m in ("18S", "25S", "5.8S"):
            v = r[m]
            ok = covered("00035", m, v, f"__{m}_rRNA")
            out.append(("00035", m, v["spearman_listed"][0], v["rep_ours"], v["rep_pub"], v["auroc_ours"] if ok else None, v["auroc_pub_missing_as_0"] if ok else None))
    r = load("00009")
    if r:
        for cond in ("in_vivo", "in_vitro"):
            for e in r[cond]["elements"]:
                if not covered("00009", f"{e['structure']} {cond}", e, e["structure"], cond):
                    continue
                out.append(("00009", f"{e['structure'].split('_')[1]}, {cond.replace('_', ' ')}", e["spearman"], None, None, e["auroc_ours"], e["auroc_pub"]))
    r = load("00063")
    if r:
        for m in ("18S", "28S"):
            v = r[m]
            ok = covered("00063", m, v, f"__{m}_rRNA")
            out.append(("00063", m, v["spearman"][0], v["rep_ours"], v["rep_pub"], v["auroc_ours"] if ok else None, v["auroc_pub"] if ok else None))
    r = load40()
    if r:
        for x in sorted(picks40(r), key=lambda x: (x["group"], x["cls"])):
            lab = f"{x['cls'].replace('_', ' ')}, {x['group'].replace('_', ' ')}"
            g40 = [g for g in REP_COV[REP_COV.ds == "rnastruct00040"].group.unique() if g.lower().endswith(x["group"].lower())]
            co = min((replicate_coverage("00040", g, x["structure"]) for g in g40), default=float("nan"))
            if not co >= MIN_COV_C:
                COV_DROPPED.append(("00040", lab, round(co, 2), None))
                continue
            out.append(("00040", lab, x["spearman"], None, None, x["auroc_ours"], x["auroc_pub"]))
    for ds in ("00028", "00030", "00046", "00047", "00048", "00049", "00051", "00053", "00072", "00074", "00075", "00101", "00102", "00103", "00104", "00105", "00119"):
        r = load(ds)
        if r:
            out += generic(ds, r)
    for ds in ("00097", "00098"):
        r = load(ds)
        if r:
            out += generic(ds, r, keep=lambda e: e.get("bases") == "all")
    for ds in ("00071", "00085"):
        r = load(ds)
        if r:
            for m in r:
                out += generic(ds, r[m])
    for ds in ("00099", "00139"):
        r = load(ds)
        if r:
            for g in r:
                for m in r[g]:
                    out += generic(ds, r[g][m], GROUP_LABEL.get(g, g), group=g)
    r = load("00014")
    if r:
        for cond in ("in_vivo", "in_vitro"):
            out += generic("00014", r[cond]["NS1_NEP_8"], cond.replace("_", " "), group=cond)
    r = load("00100")
    if r:
        for strain in ("WT", "dbp7KO"):
            for m in ("18S", "5.8S", "25S"):
                out += generic("00100", r[strain][m], f"{m} {strain}", group=strain)
    r = load("00136")
    if r:
        for cell in ("C636", "Vero"):
            out += generic("00136", r[cell], cell, group=cell)
    return out


def units():
    # one entry per molecule or condition: (dataset, label, rho ours vs published, replicate agreement of ours)
    u = []
    def add(ds, lab, rho, rep):
        u.append((ds, lab, float(rho), None if rep is None else float(np.mean(rep))))
    for ds, rk, repk in (("00025", "ours_mean_vs_pub_merge", "ours_rep1_vs_rep2"), ("00028", "ours_mean_vs_pub_mean", "ours_rep1_vs_rep2"),
                         ("00030", "ours_mean_vs_pub", "ours_rep1_vs_rep2")):
        r = load(ds)
        if r:
            add(ds, "genome", r[rk][0], r[repk][0])
    for ds in ("00046", "00047", "00048", "00049", "00051", "00052", "00053"):
        r = load(ds)
        if r:
            add(ds, "genome", r["spearman"][0], r["ours_replicates_median"])
    for ds in ("00072", "00101", "00102", "00103", "00104"):
        r = load(ds)
        if r:
            add(ds, "genome", r["spearman"][0], r["ours_rep1_vs_rep2"])
    for ds in ("00074", "00119"):
        r = load(ds)
        if r:
            add(ds, "genome", r["spearman"][0], r["rep_ours"][0])
    for ds in ("00075", "00105", "00106"):
        r = load(ds)
        if r:
            add(ds, "genome", r["spearman"][0], r["rep_ours"])
    for ds in ("00097", "00098"):
        r = load(ds)
        if r:
            add(ds, "genome", r["groups"]["all"]["spearman"][0], r["groups"]["all"]["rep_ours"])
    r = load("00014")
    if r:
        for cond in ("in_vivo", "in_vitro"):
            segs = [v for k, v in r[cond].items() if k != "all_segments"]
            add("00014", cond, r[cond]["all_segments"]["spearman"][0], np.median([v["rep_ours"][0] for v in segs]))
    r = load("00009")
    if r:
        for cond in ("in_vivo", "in_vitro"):
            add("00009", cond, r[cond]["spearman"], r[cond]["rep_ours"])
    r = load("00136")
    if r:
        for cell in ("C636", "Vero"):
            add("00136", cell, r[cell]["spearman"][0], r[cell]["rep_ours"][0])
    r = load("00140")
    if r:
        for g in ("Escherichia_coli_K-12_invitro", "Escherichia_coli_K-12", "Escherichia_coli_K-12_Rif", "Escherichia_coli_K-12_Rif_Spc"):
            add("00140", g, r[g]["spearman_AC"][0], r[g]["ours_rep_AC"])
    r = load("00035")
    if r:
        for m in ("18S", "25S", "5.8S"):
            add("00035", m, r[m]["spearman_listed"][0], r[m]["rep_ours"])
    r = load("00100")
    if r:
        for strain in ("WT", "dbp7KO"):
            for m in ("18S", "5.8S", "25S"):
                add("00100", f"{m} {strain}", r[strain][m]["spearman"][0], r[strain][m]["rep_ours"])
    for ds in ("00071", "00085"):
        r = load(ds)
        if r:
            for m, v in r.items():
                add(ds, m, v["spearman"][0], v["rep_ours"] or None)
    for ds in ("00099", "00139"):
        r = load(ds)
        if r:
            for g, mols in r.items():
                for m, v in mols.items():
                    add(ds, f"{m} {GROUP_LABEL.get(g, g)}", v["spearman"][0], v["rep_ours"] or None)
    r = load("00063")
    if r:
        for m in ("18S", "28S"):
            add("00063", m, r[m]["spearman"][0], r[m]["rep_ours"])
    r = load40()
    r4 = load("00040")
    if r4:
        for cond in ("in_vivo", "in_vitro"):
            for cls, v in r4[cond]["by_class"].items():
                if v["n"] >= 2:
                    add("00040", f"{cls} {cond}", v["median_spearman"], v["median_rep_spearman"])
    return u


FS_A = 5.8


def panel_a(ax, un):
    # one row per study: what it is, and the agreement (rho) of each molecule or condition with the published profile; tick = replicate agreement of ours
    n = len(STUDIES)
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(-n - 0.2, 1.15)
    xs = [0.03] * 5
    cols = [[] for _ in xs]  # text pieces per cell, placed once their widths are known
    for j, c in enumerate(["datasets", "organism", "probe", "context", "published\nanalysis"]):
        cols[j].append([ax.text(0, 0.95, c, fontweight="bold", va="center", color=INK, fontsize=FS_A, linespacing=1.0)])
    x0, x1 = 0.825, 0.995
    pos = lambda v: x0 + (v + 0.1) / 1.1 * (x1 - x0)
    ax.text((x0 + x1) / 2, 0.95, "Spearman ρ,\nours vs published", fontweight="bold", va="center", ha="center", color=INK, fontsize=FS_A, linespacing=1.0)
    for v in (0, 0.25, 0.5, 0.75, 1):  # axis runs from -0.1: miRNAs in vitro (00040) fall below 0
        ax.plot([pos(v)] * 2, [-n + 0.3, 0.55], color=GRID, lw=0.5, zorder=0)
        ax.text(pos(v), -n - 0.1, f"{v:g}", ha="center", va="top", fontsize=5.2, color=MUTED)
    prev = None
    for i, st in enumerate(STUDIES):
        y = -i
        if prev is not None and st[5] != prev:
            ax.plot([0, 1], [y + 0.5] * 2, color=GRID, lw=0.5)
        prev = st[5]
        colour = GROUPS[st[5]][1]
        indep = st[4] != "RNA Framework"
        ax.plot([0.01], [y], marker="o", ms=3.4, mfc=colour if indep else "white", mec=colour, mew=0.8, clip_on=False)
        org = st[1]
        sp = next((o for o in ITALIC_ORG if org.startswith(o)), None)
        cols[0].append([ax.text(0, y, st[0], va="center", color=INK, fontsize=FS_A)])
        if sp:
            t = ax.text(0, y, sp, va="center", color=INK, fontsize=FS_A, style="italic")
            cell = [t]
            if org != sp:
                cell.append(ax.annotate(org[len(sp):], xycoords=t, xy=(1, 0.5), va="center", color=INK, fontsize=FS_A))
            cols[1].append(cell)
        else:
            cols[1].append([ax.text(0, y, org, va="center", color=INK, fontsize=FS_A)])
        for j, v in zip((2, 3, 4), st[2:5]):
            cols[j].append([ax.text(0, y, v, va="center", color=INK, fontsize=FS_A)])
        for ds, lab, rho, rep in un:
            if ds not in st[6]:
                continue
            if rep is not None:
                ax.plot([pos(rep)] * 2, [y - 0.32, y + 0.32], color=MUTED, lw=0.7, zorder=2)
            ax.plot([pos(rho)], [y], marker="o", ms=3.2, mfc=colour if indep else "white", mec=colour, mew=0.5 if indep else 0.8, zorder=3, ls="none")
    r = ax.figure.canvas.get_renderer()
    aw = ax.get_window_extent(r).width
    x = 0.03
    for col in cols:
        for cell in col:
            cell[0].set_x(x)
        x += max(sum(t.get_window_extent(r).width for t in cell) for cell in col) / aw + 0.016
    assert x < x0, f"table columns run into the rho strip ({x:.3f} > {x0})"


def ecoli_16s(sheet="Extracted RNA", group="Escherichia_coli_K-12_invitro"):
    # 00140 16S under one condition: published and our mean profiles on A/C, the reference structure, and our record's offset
    g = {"__file__": os.path.join(ROOT, "rnastruct00140", "scripts", "compare.py"), "__name__": "agreement"}
    exec(open(g["__file__"]).read().split("res = {}")[0], g)
    p, o = g["published"](g["sheets"][sheet]), g["ours"](group)
    ac = g["ac"]
    om = np.where(ac, np.nanmean(np.vstack([o[1], o[2]]), 0), np.nan)
    pm = np.where(ac, np.nanmean(np.vstack([p[1], p[2]]), 0), np.nan)
    return om, pm, g["dot16"], g["OFF"], g["RES"], g["REC"]


def yeast_18s():
    # 00035 18S: our mean profile and the published one (positions counted from the 35S 3' end), with unpaired positions inside the rf-eval window
    g = {"__file__": os.path.join(ROOT, "rnastruct00035", "scripts", "compare.py"), "__name__": "agreement"}
    exec(open(g["__file__"]).read().split("res = {}")[0], g)
    rec, (chrom, start, _) = next((k, v) for k, v in g["RECS"].items() if v[2] == "18S")
    _, seq, _ = g["read_xml"](f"{g['RES']}/norm/BY4741_1/xml/{rec}.xml")
    L, ac = len(seq), np.array([b in "AC" for b in seq])
    om = np.where(ac, np.nanmean(np.vstack([g["read_xml"](f"{g['RES']}/norm/BY4741_{r}/xml/{rec}.xml")[2] for r in (1, 2)]), 0), np.nan)
    pm = np.where(ac, np.nanmean(np.vstack([g["pub_profile"](r, chrom, start, L, 0, np.nan, True) for r in (1, 2)]), 0), np.nan)
    s, e, sid = g["windows"][rec]
    unp = np.zeros(L, bool)
    unp[s - 1:e] = ~paired_mask(g["db"][sid][1])
    return om, pm, unp


def median_window(om, pm, win=100, step=50):
    starts = [s for s in range(0, len(om) - win + 1, step) if not np.isnan(spearman(om[s:s + win], pm[s:s + win], 15)[0])]
    rs = [spearman(om[s:s + win], pm[s:s + win], 15)[0] for s in starts]
    return starts[int(np.argsort(rs)[len(rs) // 2])]


def track(ax, om, pm, unp, s0, xlabel, title, pub_label, first):
    # ours above, published mirrored below, over the 100-nt window at s0 with 100 nt either side
    lo, hi = max(0, s0 - 100), min(len(om), s0 + 200)
    x = np.arange(lo, hi) + 1
    scale = lambda v: np.clip(v / np.nanpercentile(v, 95), 0, 1.5)
    ax.bar(x, np.nan_to_num(scale(om)[lo:hi]), width=0.8, color=OURS, linewidth=0)
    ax.bar(x, -np.nan_to_num(scale(pm)[lo:hi]), width=0.8, color=PUB, linewidth=0)
    for xi, u in zip(x, unp[lo:hi]):
        if u:
            ax.axvspan(xi - 0.5, xi + 0.5, ymin=0.493, ymax=0.507, color=MUTED, lw=0)
    ax.axhline(0, color=MUTED, lw=0.4)
    ax.set_xlim(lo - 2.5, hi + 3.5)
    ax.set_ylim(-2.05, 2.05)
    ax.set_yticks([-1, 0, 1], ["1", "0", "1"])
    ax.set_xlabel(xlabel, labelpad=1)
    ax.set_ylabel("reactivity\n(scaled)")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    r = spearman(om[lo:hi], pm[lo:hi], 15)[0]
    ax.set_title(title + f"; ρ = {r:.2f}", loc="left", fontsize=7, color=INK)
    ax.text(lo, 2.0, "nf-core/rnastructurome", color=OURS, va="top", fontweight="bold")
    ax.text(lo, -2.0, pub_label, color=MUTED, va="bottom", fontweight="bold")
    return lo, hi


def panel_b(axs, ec):
    om, pm, dot = ec[0], ec[1], ec[2]
    span = track(axs[0], om, pm, ~paired_mask(dot), median_window(om, pm), "16S rRNA position (nt)",
                 "00140  " + r"$\it{E.\ coli}$" + " 16S rRNA, extracted RNA, median-agreement stretch", "published (ShapeMapper 1.2)", True)
    yo, yp, yu = yeast_18s()
    track(axs[1], yo, yp, yu, median_window(yo, yp), "18S rRNA position (nt)",
          "00035  " + r"$\it{S.\ cerevisiae}$" + " 18S rRNA, median-agreement stretch", "published (authors' pipeline)", False)
    return span


def r2dt_xy(svg_path):
    # nucleotide number (1-based in the drawn sequence) -> (x, y), and the drawn sequence; reads both R2DT title styles
    import re
    svg = open(svg_path).read()
    hits = re.findall(r'<title>(?:Position: )?(\d+) \([^)]*\)[^<]*</title><text x="([\d.]+)" y="([\d.]+)"[^>]*>([ACGUT])</text>', svg)
    return {int(k): (float(x), -float(y)) for k, x, y, _ in hits}, "".join(b for *_, b in hits)


def small_rna(sid, group):
    # 00040: our mean profile and the published one over an rf-eval structure; drawn on RNAcentral's R2DT layout (r2dt/)
    g = {"__file__": os.path.join(ROOT, "rnastruct00040", "scripts", "structures.py"), "__name__": "agreement"}
    exec(open(g["__file__"]).read().split("out = []")[0], g)
    rec, s, e = g["windows"][sid]
    seq = g["db"][sid][0]
    xmls = sorted(glob.glob(f"{g['RES']}/norm/HEK293T_sRNA_{group}_*/xml/{rec}.xml"))
    om = np.nanmean(np.vstack([g["read_xml"](x)[2][s - 1:e] for x in xmls]), 0)
    _, pm = g["published_on"](seq, g["read_published"](os.path.join(g["PUB"], f"GSE146952_sRNA_icSHAPE-MaP_{g['GROUPS'][group]}_shape.txt.gz")))
    xy, drawn = r2dt_xy(os.path.join(HERE, "r2dt", "rnastruct00040_5S.svg"))
    start = drawn.index(seq)
    return om, pm, {k - 1 - start: v for k, v in xy.items()}


def human_18s():
    # 00063 18S: our and published mean profiles on the rf-eval window, drawn on R2DT's human SSU template (r2dt/)
    g = {"__file__": os.path.join(ROOT, "rnastruct00063", "scripts", "compare.py"), "__name__": "agreement"}
    code = open(g["__file__"]).read()
    exec(code.split("pub = {r: read_pub")[0], g)
    pub = {r: g["read_pub"](os.path.join(g["PUB"], f)) for r, f in g["FILES"].items()}
    sid, chrom, fa = g["MOLS"]["18S"]
    rec, s0, e0 = g["windows"][sid]
    seq = g["db"][sid][0]
    ac = np.array([b in "AC" for b in seq])
    o = []
    for r in (1, 2):
        full, on = np.full(e0, np.nan), False
        for line in open(f"{g['RES']}/norm/HEK293_{r}/wiggle/HEK293_{r}.wig"):
            if line.startswith("variableStep"):
                on = line.split("chrom=")[1].split()[0] == rec
            elif on and line[0].isdigit():
                q, v = line.split()
                if int(q) <= e0:
                    full[int(q) - 1] = float(v)
        o.append(np.where(ac, full[s0 - 1:e0], np.nan))
    ref = "".join(l.strip() for l in open(os.path.join(g["PUB"], fa)) if not l.startswith(">"))
    m = g["ref_to_ours"](ref, seq.replace("U", "T"))
    p = []
    for r in (1, 2):
        v = np.full(len(seq), np.nan)
        for rp, op in m.items():
            if (chrom, rp) in pub[r]:
                v[op] = pub[r][(chrom, rp)]
        p.append(np.where(ac, v, np.nan))
    xy, _ = r2dt_xy(os.path.join(HERE, "r2dt", "rnastruct00063_18S.svg"))
    return np.nanmean(np.vstack(o), 0), np.nanmean(np.vstack(p), 0), {k - 1: v for k, v in xy.items()}


SEQ = ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]
DIV = ["#104281", "#6da7ec", "#f0efec", "#ec8a89", "#a82a2a"]


def structures(data):
    # picked by coverage, not agreement: 00040's only structure with values at every position in both conditions, and the longest complete one elsewhere
    sid = "URS00000F9D45_9606__5S_rRNA"
    x = next(r for r in load40() if r["structure"] == sid and r["group"] == "in_vivo")
    om, pm, xy = small_rna(sid, "in_vivo")
    small = ("00040", r"$\it{H.\ sapiens}$ 5S rRNA, in vivo", om, pm, xy, "NAI-N3, all bases", (x["spearman"], x["auroc_ours"], x["auroc_pub"]))
    ho, hp, xy = human_18s()
    row = next(r for r in data if r[0] == "00063" and r[1] == "18S")
    large = ("00063", r"$\it{H.\ sapiens}$ 18S rRNA, in vivo", ho, hp, xy, "DMS, A/C", (row[2], row[5], row[6]))
    return [small, large]


def scaled(prof, idx):
    v = prof[idx]
    return np.clip(v / np.nanpercentile(v, 95), 0, 1)


COL_LABELS = []


def draw_structure(ax, v, pts, idx, cmap, vmin, title, color):
    from matplotlib.collections import LineCollection
    seg = [(pts[j], pts[j + 1]) for j in range(len(idx) - 1) if idx[j + 1] == idx[j] + 1]
    ax.add_collection(LineCollection(seg, colors=GRID, linewidths=0.5, zorder=1))
    # dot size grows for shorter RNAs, capped so small structures like 5S rRNA do not look bloated
    size = min(3.2 * (1500 / len(idx)) ** 0.6, 6)
    nod = np.isnan(v)
    ax.scatter(pts[nod, 0], pts[nod, 1], s=size * 0.3, color="#c9c8c3", lw=0, zorder=2)
    sc = ax.scatter(pts[~nod, 0], pts[~nod, 1], s=size, c=v[~nod], cmap=cmap, vmin=vmin, vmax=1, lw=0, zorder=3)
    ax.set_aspect("equal")
    ax.set_anchor("N")
    ax.axis("off")
    ax.margins(0.03)
    COL_LABELS.append((ax, title, color))
    return sc


def panel_structures(rows_ax, data):
    # per structure: our profile, the published one, and their difference, each profile scaled to its 95th percentile on the structure
    from matplotlib.colors import LinearSegmentedColormap
    seq_cmap = LinearSegmentedColormap.from_list("react", SEQ)
    div_cmap = LinearSegmentedColormap.from_list("diff", DIV[::-1])
    sc = dc = None
    for (ax_o, ax_p, ax_d), (ds, label, om, pm, xy, chem, (rho, ao, ap)) in zip(rows_ax, structures(data)):
        idx = np.array(sorted(i for i in xy if 0 <= i < len(om)))
        pts = np.array([xy[i] for i in idx])
        so, sp = scaled(om, idx), scaled(pm, idx)
        sc = draw_structure(ax_o, so, pts, idx, seq_cmap, 0, "nf-core/rnastructurome", OURS)
        draw_structure(ax_p, sp, pts, idx, seq_cmap, 0, "published", MUTED)
        dc = draw_structure(ax_d, so - sp, pts, idx, div_cmap, -1, "difference", INK)
        box = ax_p.get_subplotspec().get_position(ax_p.figure)
        x = TITLE_X
        ax_p.figure.text(x, box.y1 + 0.32 / ax_p.figure.get_figheight(), f"{ds}  {label}", ha="left", fontsize=7, color=INK, fontweight="bold")
        ax_p.figure.text(x, box.y1 + 0.17 / ax_p.figure.get_figheight(), f"{chem} · ρ = {rho:.2f} · AUROC {ao:.2f} ours, {ap:.2f} published", ha="left", fontsize=6, color=MUTED)
    return sc, dc


def panel_scatter(ax, data):
    d = [r for r in data if r[5] is not None and r[6] is not None and not np.isnan(r[6])]
    lo = min(min(r[5], r[6]) for r in d)
    lims = (np.floor(lo * 20) / 20 - 0.02, 0.95)
    ax.plot(lims, lims, color=MUTED, lw=0.6, ls=(0, (3, 2)), zorder=1)
    for r in d:
        colour = GROUPS[GROUP[r[0]]][1]
        # filled markers get a thin surface ring so overlapping points stay separate
        filled = INDEP[r[0]]
        ax.plot([r[6]], [r[5]], marker=marker(r[0]), ms=3.6 if filled else 3.4, mew=0.35 if filled else 0.8, alpha=0.9,
                mec="white" if filled else colour, mfc=colour if filled else "white", zorder=4 if filled else 3)
    ax.set_xlim(*lims)
    ax.set_ylim(*lims)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9])
    ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9])
    ax.set_aspect("equal")
    ax.set_xlabel("AUROC, published profile")
    ax.set_ylabel("AUROC, nf-core/rnastructurome")
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    from matplotlib.lines import Line2D
    k = lambda **kw: Line2D([], [], ls="none", ms=4, **kw)
    hs = [k(marker="o", mfc=c, mec=c, label=f"$\\it{{{lab.replace(' ', '~')}}}$" if lab in ITALIC_ORG else lab) for lab, c in GROUPS.values()]
    hs += [k(marker="o", mfc=MUTED, mec=MUTED, label="published with another method"), k(marker="o", mfc="white", mec=MUTED, label="published with RNA Framework")]
    ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=5.3, frameon=False, handletextpad=0.3, columnspacing=0.8, labelspacing=0.3)
    # agreement between the two profiles: the figures quoted in the text
    ours, pub = np.array([r[5] for r in d]), np.array([r[6] for r in d])
    print(f"c: {len(d)} points from {len({r[0] for r in d})} datasets; median |AUROC difference| {np.median(abs(ours - pub)):.3f}; Pearson r {np.corrcoef(ours, pub)[0, 1]:.2f}; ours ahead on {(ours > pub).sum()}, behind on {(ours < pub).sum()}")
    for flag, name in ((True, "independent"), (False, "RNA Framework")):
        m = np.array([INDEP[r[0]] == flag for r in d])
        print(f"   {name}: {m.sum()} points, median difference {np.median(abs(ours - pub)[m]):.3f}, mean signed {np.mean((ours - pub)[m]):+.3f}")


data = rows()
print(f"panel c coverage >= {MIN_COV_C}: dropped {len(COV_DROPPED)}, no coverage recorded {len(COV_MISSING)}, not in rfeval_all {len(NOT_IN_RFEVAL_ALL)}")
for x in COV_DROPPED + [x + ("not in rfeval_all",) for x in NOT_IN_RFEVAL_ALL] + [x + ("no coverage",) for x in COV_MISSING]:
    print("   left out:", *x)
for x in COV_DROPPED:
    print("   dropped", *x)
for x in COV_MISSING:
    print("   missing", *x)
un = units()
ec = ecoli_16s()
A_IN, B_IN, D_IN, SP1, SP2 = len(STUDIES) * 0.165 + 0.65, 1.85, 2.8, 0.35, 0.95
H = A_IN + SP1 + B_IN + SP2 + D_IN + 0.85
fig = plt.figure(figsize=(7.1, H))
gs = fig.add_gridspec(5, 1, height_ratios=[A_IN, SP1, B_IN, SP2, D_IN], hspace=0, top=1 - 0.25 / H, bottom=0.6 / H, left=0.02, right=0.99)
# a: the table with its agreement strip, and the AUROC scatter on its right
ag = gs[0].subgridspec(2, 2, width_ratios=[3.2, 1], height_ratios=[1, 0.62], wspace=0.14, hspace=0)
axes = {"a": fig.add_subplot(ag[:, 0]), "c": fig.add_subplot(ag[0, 1])}
bg = gs[2].subgridspec(2, 1, hspace=0.85)
axes["b"], axes["b2"] = fig.add_subplot(bg[0]), fig.add_subplot(bg[1])
# tracks narrower than the page, left-aligned, so 300 nt are not stretched
for k in ("b", "b2"):
    pb = axes[k].get_position()
    axes[k].set_position([pb.x0, pb.y0, pb.width * 0.86, pb.height])
# c: 5S rRNA row shorter than the 18S rRNA row
cg = gs[4].subgridspec(2, 3, wspace=0.04, hspace=0.43, height_ratios=[0.6, 1])
rows_ax = [tuple(fig.add_subplot(cg[r, c]) for c in range(3)) for r in (0, 1)]
axes["d"] = rows_ax[0][0]
pa = axes["a"].get_position()
axes["a"].set_position([pa.x0 - 0.025, pa.y0, pa.width, pa.height])
panel_a(axes["a"], un)
panel_b([axes["b"], axes["b2"]], ec)
fig.canvas.draw()
TITLE_X = axes["b"].get_position().x0
sc, dc = panel_structures(rows_ax, data)
fy = lambda inches: inches / H
for (x0, mapp, ticks, labels) in ((0.16, sc, [0, 1], ["low", "high (95th percentile)"]),
                                  (0.58, dc, [-1, 0, 1], ["published higher", "equal", "ours higher"])):
    cax = fig.add_axes([x0, fy(0.22), 0.28, fy(0.05)])
    cb = fig.colorbar(mapp, cax=cax, orientation="horizontal")
    cb.set_ticks(ticks, labels=labels)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0, labelsize=6, pad=2)
fig.text(0.30, fy(0.35), "reactivity (scaled)", ha="center", fontsize=6, color=INK)
fig.text(0.72, fy(0.35), "difference, ours − published", ha="center", fontsize=6, color=INK)
panel_scatter(axes["c"], data)
# panel letters share the figure's left edge: a (table and AUROC scatter), b (tracks), c (structures)
fig.canvas.draw()
inv = fig.transFigure.inverted()
# column labels: one x per column (the leftmost drawing's edge), just above each drawing
for c in range(3):
    xc = min(rows_ax[r][c].get_position().x0 for r in range(2))
    for ax_s, title, color in COL_LABELS:
        if any(ax_s is rows_ax[r][c] for r in range(2)):
            fig.text(xc, ax_s.get_position().y1 + 0.02 / H, title, ha="left", va="bottom", fontsize=6.5, color=color, fontweight="bold")
for k, a in (("a", "a"), ("b", "b"), ("c", "d")):
    y = (axes[a].title.get_window_extent() if axes[a].get_title(loc="left") else axes[a].get_window_extent()).transformed(inv).y1
    if a == "d":
        y = axes[a].get_window_extent().transformed(inv).y1 + 0.32 / H
    fig.text(0.0, y + 0.003, k, fontsize=9, fontweight="bold", va="bottom", ha="left")
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(HERE, f"agreement.{ext}"), dpi=300, bbox_inches="tight")
# the supplement prints a + b and c on separate pages: split halfway between b's x label and c's letter
from matplotlib.transforms import Bbox
r = fig.canvas.get_renderer()
tb = fig.get_tightbbox(r)
cut = (axes["b2"].get_tightbbox(r).y0 / fig.dpi + max(t.get_window_extent(r).y1 for t in fig.texts if t.get_text() == "c") / fig.dpi) / 2
for name, (y0, y1) in (("agreement_ab", (cut, tb.y1)), ("agreement_c", (tb.y0, cut))):
    fig.savefig(os.path.join(HERE, f"{name}.png"), dpi=300, bbox_inches=Bbox([[tb.x0 - 0.03, y0 - 0.03], [tb.x1 + 0.03, y1 + 0.03]]))
json.dump({"agreement": [dict(zip(["dataset", "unit", "rho", "rep_ours"], r)) for r in un],
           "structures": [dict(zip(["dataset", "molecule", "rho", "rep_ours", "rep_pub", "auroc_ours", "auroc_pub"], r)) for r in data]},
          open(os.path.join(HERE, "agreement_data.json"), "w"), indent=1, default=float)
