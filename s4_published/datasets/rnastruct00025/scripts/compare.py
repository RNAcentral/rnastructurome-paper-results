#!/usr/bin/env python3
# rnastruct00025: compare our rf-norm profiles on MT510999.1 with the published SHAPE-MaP reactivities (GSE151327)
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_wig, read_xml, readable_bases, spearman, window_spearman
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00025")
REF = os.path.join(REPO, "shared/data/references/release28/sars_cov_2/rfeval")
PUB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "published")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results.json")

ours = {r: read_xml(f"{RES}/norm/SARS-CoV-2_Leiden-0002_in_vitro_{r}/xml/MT510999.1.xml")[2] for r in (1, 2)}
L = len(ours[1])
mean = np.nanmean(np.vstack([ours[1], ours[2]]), axis=0)
pub = {k: read_wig(f"{PUB}/GSE151327_SARS_NAI_vs_DMSO_raw_{k}.wig.gz", L + 200) for k in ("merge", "rep1", "rep2")}


def shift(p, off):
    # published position i maps to ours i + off
    out = np.full(L, np.nan)
    for i in range(L):
        j = i - off
        if 0 <= j < len(p):
            out[i] = p[j]
    return out


scan = {off: spearman(mean, shift(pub["merge"], off))[0] for off in range(-40, 41)}
off = max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1))
pub = {k: shift(v, off) for k, v in pub.items()}

res = {"offset_pub_to_ours": off, "offset_spearman": scan[off], "next_best_offset_spearman": sorted(v for v in scan.values() if not np.isnan(v))[-2],
       "length": L, "ours_positions": {r: int((~np.isnan(ours[r])).sum()) for r in (1, 2)},
       "pub_positions": {k: int((~np.isnan(v)).sum()) for k, v in pub.items()}}
res["ours_rep1_vs_rep2"] = spearman(ours[1], ours[2])
res["pub_rep1_vs_rep2"] = spearman(pub["rep1"], pub["rep2"])
res["ours_mean_vs_pub_merge"] = spearman(mean, pub["merge"])
res["ours_mean_vs_pub_merge_pearson_w95"] = pearson_winsor(mean, pub["merge"])
for r in (1, 2):
    res[f"ours_rep{r}_vs_pub_rep{r}"] = spearman(ours[r], pub[f"rep{r}"])
w = window_spearman(mean, pub["merge"])
wr = window_spearman(ours[1], ours[2])
res["windows_50nt"] = {"n": len(w), "median": float(np.median(w)), "q25": float(np.percentile(w, 25)), "frac_gt_0.5": float((w > 0.5).mean()),
                       "ours_rep_median": float(np.median(wr))}

db, rows = read_db(f"{REF}/sars2_elements.db"), []
for line in open(f"{REF}/sars2_elements.windows.tsv"):
    if line.startswith("#"):
        continue
    ref_id, s, e, sid = line.split()[:4]
    if ref_id != "MT510999.1" or sid not in db:
        continue
    s, e = int(s), int(e)
    seq, dot = db[sid]
    if len(dot) != e - s + 1:
        continue
    a_o, a_p = auroc(mean[s - 1:e], dot), auroc(pub["merge"][s - 1:e], dot)
    rows.append({"structure": sid, "start": s, "end": e, "auroc_ours": a_o, "auroc_pub": a_p,
                 "spearman": spearman(mean[s - 1:e], pub["merge"][s - 1:e], 10)[0],
                 "cov_ours": coverage(mean[s - 1:e], seq, readable_bases("00025")), "cov_pub": coverage(pub["merge"][s - 1:e], seq, readable_bases("00025"))})
res["elements"] = rows
ok = [r for r in rows if not np.isnan(r["auroc_ours"]) and not np.isnan(r["auroc_pub"])]
res["elements_summary"] = {"n": len(ok), "median_auroc_ours": float(np.median([r["auroc_ours"] for r in ok])),
                           "median_auroc_pub": float(np.median([r["auroc_pub"] for r in ok])),
                           "ours_higher": sum(r["auroc_ours"] > r["auroc_pub"] for r in ok),
                           "median_spearman": float(np.nanmedian([r["spearman"] for r in ok]))}
json.dump(res, open(OUT, "w"), indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else float(x))
print(json.dumps({k: v for k, v in res.items() if k != "elements"}, indent=1, default=float))
