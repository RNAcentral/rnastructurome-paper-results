#!/usr/bin/env python3
# Compare rnastruct00009 (Zika MR766 icSHAPE) with the published icSHAPE profiles (Li et al. 2018, from the authors' RASP database)
import glob, gzip, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml, read_db, spearman, auroc, coverage, readable_bases
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00009")
REF = os.path.join(REPO, "shared/data/references/release28/zika_virus/rfeval")
PUB = os.path.join(HERE, "..", "published")
REC, PUB_CHROM = "AY632535.2", "MR766"
CONDS = {"in_vivo": "vivo", "in_vitro": "vitro"}


def read_pub(cond, length):
    # RASP bed: 0-based half-open runs of one value per strain; NA = no value
    v = np.full(length, np.nan)
    f = glob.glob(os.path.join(PUB, f"x_{cond}", "*.bed.gz"))[0]
    for line in gzip.open(f, "rt"):
        chrom, s, e, _, x, _ = line.rstrip("\n").split("\t")
        if chrom == PUB_CHROM and x != "NA":
            v[int(s):min(int(e), length)] = float(x)
    return v


db = read_db(f"{REF}/zikv_elements.db")
windows = [l.split()[:4] for l in open(f"{REF}/zikv_elements.windows.tsv") if not l.startswith("#") and l.split()[0] == REC]
res = {}
for group, tag in CONDS.items():
    reps = [read_xml(f"{RES}/norm/Zika_MR766_{group}_{r}/xml/{REC}.xml")[2] for r in (1, 2)]
    om = np.nanmean(np.vstack(reps), 0)
    pm = read_pub(tag, len(om))
    # published coordinates already match AY632535.2: offset 0 is best genome-wide and in every 1-kb window
    scan = {k: spearman(om, np.roll(pm, k))[0] for k in range(-5, 6)}
    elements = []
    for _, s, e, sid in windows:
        s, e = int(s), int(e)
        dot = db[sid][1]
        elements.append({"structure": sid, "start": s, "end": e, "auroc_ours": auroc(om[s - 1:e], dot), "auroc_pub": auroc(pm[s - 1:e], dot),
                         "spearman": spearman(om[s - 1:e], pm[s - 1:e], 10)[0],
                         "ours_values": int((~np.isnan(om[s - 1:e])).sum()), "pub_values": int((~np.isnan(pm[s - 1:e])).sum()),
                         "cov_ours": coverage(om[s - 1:e], db[sid][0], readable_bases("00009")), "cov_pub": coverage(pm[s - 1:e], db[sid][0], readable_bases("00009"))})
    res[group] = {"offset_check_best": max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1)), "spearman": spearman(om, pm)[0],
                  "rep_ours": spearman(reps[0], reps[1])[0], "ours_values": int((~np.isnan(om)).sum()), "pub_values": int((~np.isnan(pm)).sum()),
                  "elements": elements}
json.dump(res, open(os.path.join(HERE, "..", "results.json"), "w"), indent=1, default=float)
for g, r in res.items():
    print(g, "rho", round(r["spearman"], 3), "rep ours", round(r["rep_ours"], 3), "offset", r["offset_check_best"], "values", r["ours_values"], r["pub_values"])
    for e in r["elements"]:
        print("  ", e["structure"], round(e["auroc_ours"], 3), round(e["auroc_pub"], 3), round(e["spearman"], 3), e["ours_values"], e["pub_values"])
