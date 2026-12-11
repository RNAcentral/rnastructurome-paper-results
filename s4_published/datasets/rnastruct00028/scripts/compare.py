#!/usr/bin/env python3
# rnastruct00028: compare our rf-norm profiles on MT510999.1 with the published DMS-MaPseq reactivities (GSE158052, on MT415321.1)
import json, os, sys
import numpy as np
from Bio import Align
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_wig, read_xml, readable_bases, spearman, window_spearman
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00028")
REF = os.path.join(REPO, "shared/data/references/release28/sars_cov_2/rfeval")
PUB = os.path.join(HERE, "..", "published")
OUT = os.path.join(HERE, "..", "results.json")
FILES = {1: "GSM4787260_SARS_DMSMaPseq_replicate1.wig.gz", 2: "GSM4787261_SARS_DMSMaPseq_replicate2.wig.gz"}

_, seq, _ = read_xml(f"{RES}/norm/SARS-CoV-2_Leiden-0002_in_vitro_1/xml/MT510999.1.xml")
seq = seq.upper().replace("U", "T")
L = len(seq)
ac = np.array([b in "AC" for b in seq])
ours = {r: np.where(ac, read_xml(f"{RES}/norm/SARS-CoV-2_Leiden-0002_in_vitro_{r}/xml/MT510999.1.xml")[2], np.nan) for r in (1, 2)}
mean = np.nanmean(np.vstack([ours[1], ours[2]]), axis=0)

# published positions are on MT415321.1; map them onto MT510999.1 through a global alignment
ref = "".join(l.strip() for l in open(os.path.join(PUB, "MT415321.1.fa")) if not l.startswith(">")).upper()
aln = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-1, mismatch_score=-1).align(ref, seq)[0]
m = {}
for (r0, r1), (o0, o1) in zip(*aln.aligned):
    for k in range(r1 - r0):
        m[r0 + k] = o0 + k
mismatches = sum(ref[r] != seq[o] for r, o in m.items())


def to_ours(p):
    out = np.full(L, np.nan)
    for r, o in m.items():
        if r < len(p):
            out[o] = p[r]
    return np.where(ac, out, np.nan)


raw = {r: read_wig(os.path.join(PUB, f), len(ref)) for r, f in FILES.items()}
pub = {r: to_ours(v) for r, v in raw.items()}
pmean = np.nanmean(np.vstack([pub[1], pub[2]]), axis=0)
scan = {k: spearman(mean, np.roll(pmean, k))[0] for k in range(-5, 6)}

res = {"length": L, "aligned_positions": len(m), "mismatches": mismatches, "offset_check_best": max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1)),
       "AC_positions": int(ac.sum()), "ours_positions": {r: int((~np.isnan(ours[r])).sum()) for r in (1, 2)},
       "pub_positions": {r: int((~np.isnan(pub[r])).sum()) for r in (1, 2)},
       "pub_raw_on_AC": {r: float(np.mean([ref[i] in "AC" for i in np.where(~np.isnan(raw[r]))[0]])) for r in (1, 2)}}
res["ours_rep1_vs_rep2"] = spearman(ours[1], ours[2])
res["pub_rep1_vs_rep2"] = spearman(pub[1], pub[2])
res["ours_mean_vs_pub_mean"] = spearman(mean, pmean)
res["ours_mean_vs_pub_mean_pearson_w95"] = pearson_winsor(mean, pmean)
for r in (1, 2):
    res[f"ours_rep{r}_vs_pub_rep{r}"] = spearman(ours[r], pub[r])
w = window_spearman(mean, pmean, 100, 50, 20)
wr = window_spearman(ours[1], ours[2], 100, 50, 20)
res["windows_100nt"] = {"n": len(w), "median": float(np.median(w)), "q25": float(np.percentile(w, 25)), "frac_gt_0.5": float((w > 0.5).mean()),
                        "min": float(w.min()), "ours_rep_median": float(np.median(wr))}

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
    rows.append({"structure": sid, "start": s, "end": e, "auroc_ours": auroc(mean[s - 1:e], dot), "auroc_pub": auroc(pmean[s - 1:e], dot),
                 "spearman": spearman(mean[s - 1:e], pmean[s - 1:e], 10)[0], "n_ours": int((~np.isnan(mean[s - 1:e])).sum()),
                 "n_pub": int((~np.isnan(pmean[s - 1:e])).sum()),
                 "cov_ours": coverage(mean[s - 1:e], db[sid][0], readable_bases("00028")), "cov_pub": coverage(pmean[s - 1:e], db[sid][0], readable_bases("00028"))})
res["elements"] = rows
ok = [r for r in rows if not np.isnan(r["auroc_ours"]) and not np.isnan(r["auroc_pub"])]
res["elements_summary"] = {"n": len(ok), "median_auroc_ours": float(np.median([r["auroc_ours"] for r in ok])),
                           "median_auroc_pub": float(np.median([r["auroc_pub"] for r in ok])),
                           "ours_higher": sum(r["auroc_ours"] > r["auroc_pub"] for r in ok),
                           "median_spearman": float(np.nanmedian([r["spearman"] for r in ok]))}
# coverage at the 3' end, where the 00025 comparison found a difference
res["last_100nt_positions"] = {"ours": int((~np.isnan(mean[-100:])).sum()), "pub": int((~np.isnan(pmean[-100:])).sum()), "AC": int(ac[-100:].sum())}
json.dump(res, open(OUT, "w"), indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else float(x))
print(json.dumps({k: v for k, v in res.items() if k != "elements"}, indent=1, default=float))
for r in rows:
    print(r["structure"], r["start"], r["end"], round(r["auroc_ours"], 3), round(r["auroc_pub"], 3), round(r["spearman"], 3), r["n_ours"], r["n_pub"])
