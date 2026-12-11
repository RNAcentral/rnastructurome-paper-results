#!/usr/bin/env python3
# rnastruct00030: compare our rf-norm profiles on MT510999.1 with the published DMS-MaPseq reactivities (GSE151327 DMS_invitro.wig, replicates merged)
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_wig, read_xml, readable_bases, spearman, window_spearman
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00030")
REF = os.path.join(REPO, "shared/data/references/release28/sars_cov_2/rfeval")
PUB = os.path.join(HERE, "..", "published")
OUT = os.path.join(HERE, "..", "results.json")

xml = {r: read_xml(f"{RES}/norm/SARS-CoV-2_Leiden-0002_in_vitro_{r}/xml/MT510999.1.xml") for r in (1, 2)}
seq = xml[1][1].upper()
L = len(seq)
ac = np.array([b in "AC" for b in seq])
ours = {r: np.where(ac, v[2], np.nan) for r, v in xml.items()}
mean = np.nanmean(np.vstack([ours[1], ours[2]]), axis=0)
raw = read_wig(f"{PUB}/GSE151327_DMS_invitro.wig.gz", L + 200)


def shift(p, off):
    # published position i maps to ours i + off
    out = np.full(L, np.nan)
    for i in range(L):
        if 0 <= i - off < len(p):
            out[i] = p[i - off]
    return out


scan = {off: spearman(mean, shift(raw, off))[0] for off in range(-40, 41)}
off = max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1))
pub = np.where(ac, shift(raw, off), np.nan)
pub_on_ac = float(np.mean(ac[~np.isnan(shift(raw, off))]))

w = window_spearman(mean, pub, 100, 50, 20)
lows = []
for s in range(0, L - 100 + 1, 50):
    r, n = spearman(mean[s:s + 100], pub[s:s + 100])
    if n >= 20 and not np.isnan(r):
        lows.append((float(r), s + 1, n))
res = {"offset_pub_to_ours": off, "offset_spearman": scan[off], "next_best_offset_spearman": sorted(v for v in scan.values() if not np.isnan(v))[-2],
       "pub_values_on_AC": pub_on_ac, "AC_positions": int(ac.sum()),
       "ours_positions": {r: int((~np.isnan(v)).sum()) for r, v in ours.items()}, "pub_positions": int((~np.isnan(pub)).sum()),
       "ours_rep1_vs_rep2": spearman(ours[1], ours[2]), "ours_mean_vs_pub": spearman(mean, pub), "pearson_w95": pearson_winsor(mean, pub),
       "ours_rep_vs_pub": {r: spearman(v, pub)[0] for r, v in ours.items()},
       "windows_100nt": {"n": len(w), "median": float(np.median(w)), "q25": float(np.percentile(w, 25)), "frac_gt_0.5": float((w > 0.5).mean()), "min": float(w.min())},
       "lowest_windows": sorted(lows)[:5],
       "last_100nt": {"ours": int((~np.isnan(mean[-100:])).sum()), "pub": int((~np.isnan(pub[-100:])).sum()), "AC": int(ac[-100:].sum())},
       "first_100nt": {"ours": int((~np.isnan(mean[:100])).sum()), "pub": int((~np.isnan(pub[:100])).sum()), "AC": int(ac[:100].sum())}}
db, rows = read_db(f"{REF}/sars2_elements.db"), []
for line in open(f"{REF}/sars2_elements.windows.tsv"):
    if line.startswith("#"):
        continue
    ref_id, s, e, sid = line.split()[:4]
    if ref_id != "MT510999.1" or sid not in db:
        continue
    s, e = int(s), int(e)
    dot = db[sid][1]
    if len(dot) != e - s + 1:
        continue
    rows.append({"structure": sid, "start": s, "end": e, "auroc_ours": auroc(mean[s - 1:e], dot), "auroc_pub": auroc(pub[s - 1:e], dot),
                 "auroc_ours_reps": [auroc(v[s - 1:e], dot) for v in ours.values()],
                 "spearman": spearman(mean[s - 1:e], pub[s - 1:e], 10)[0], "n_ours": int((~np.isnan(mean[s - 1:e])).sum()), "n_pub": int((~np.isnan(pub[s - 1:e])).sum()),
                 "cov_ours": coverage(mean[s - 1:e], db[sid][0], readable_bases("00030")), "cov_pub": coverage(pub[s - 1:e], db[sid][0], readable_bases("00030"))})
res["elements"] = rows
json.dump(res, open(OUT, "w"), indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else float(x))
print(json.dumps({k: v for k, v in res.items() if k != "elements"}, indent=1, default=float))
for r in rows:
    print(r["structure"], r["start"], r["end"], round(r["auroc_ours"], 3), round(r["auroc_pub"], 3), round(r["spearman"], 3), r["n_ours"], r["n_pub"], [round(x, 3) for x in r["auroc_ours_reps"]])
