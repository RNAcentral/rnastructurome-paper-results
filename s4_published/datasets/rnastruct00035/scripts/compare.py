#!/usr/bin/env python3
# rnastruct00035: compare our yeast rRNA rf-norm profiles with the published DMS-MaPseq normalised signal (Zubradt et al. 2017, GSE84537)
import gzip, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_xml, readable_bases, spearman, window_spearman
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00035")
RFE = os.path.join(REPO, "shared/data/references/release28/saccharomyces_cerevisiae/rfeval")
PUB = os.path.join(HERE, "..", "published")
FILES = {1: "GSM2241644_TGIRT_DMSvivo_Yeast_rRNA_COUNTS_Minus_NormSignal_Rep1.txt.gz",
         2: "GSM2241645_TGIRT_DMSvivo_Yeast_rRNA_COUNTS_Minus_NormSignal_Rep2.txt.gz"}
# our record -> (published chrom, 1-based start of our position 1 in that chrom)
# Yeast small-RNA transcriptome records; the genome-route run used the same molecules with copy suffixes (.457, .440, .419, .469)
RECS = {"URS00005F2C2D_559292": ("RDN37-1", 701, "18S"), "URS00001BF64E_559292": ("RDN37-1", 2862, "5.8S"),
        "URS000061F377_559292": ("RDN37-1", 3252, "25S"), "URS000055688D_559292": ("RDN5-1", 1, "5S")}

pub = {}
for rep, f in FILES.items():
    d = {}
    for line in gzip.open(os.path.join(PUB, f), "rt"):
        c, p, v = line.split()
        d[(c, int(p))] = float(v)
    pub[rep] = d
windows = {l.split()[0]: (int(l.split()[1]), int(l.split()[2]), l.split()[3]) for l in open(f"{RFE}/small_rna.windows.tsv") if not l.startswith("#")}
db = read_db(f"{RFE}/small_rna.db")


CHROM_LEN = {"RDN37-1": 6858, "RDN5-1": 121}
REVERSE = {}  # chrom -> True when published positions count from the transcript's 3' end (set per record below)


def pub_profile(rep, chrom, start, L, off=0, missing=np.nan, rev=None):
    rev = REVERSE.get(chrom, False) if rev is None else rev
    pos = lambda i: CHROM_LEN[chrom] - (start + i + off) + 1 if rev else start + i + off
    return np.array([pub[rep].get((chrom, pos(i)), missing) for i in range(L)])


res = {}
for rec, (chrom, start, name) in RECS.items():
    _, seq, _ = read_xml(f"{RES}/norm/BY4741_1/xml/{rec}.xml")
    L = len(seq)
    ac = np.array([b in "AC" for b in seq])
    o = {r: np.where(ac, read_xml(f"{RES}/norm/BY4741_{r}/xml/{rec}.xml")[2], np.nan) for r in (1, 2)}
    om = np.nanmean(np.vstack([o[1], o[2]]), 0)
    scan = {(rv, k): spearman(om, np.where(ac, np.nanmean(np.vstack([pub_profile(r, chrom, start, L, k, 0.0, rv) for r in (1, 2)]), 0), np.nan))[0]
            for rv in (False, True) for k in range(-5, 6)}
    best = max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1))
    REVERSE[chrom] = best[0]
    p = {r: np.where(ac, pub_profile(r, chrom, start, L), np.nan) for r in (1, 2)}
    p0 = {r: np.where(ac, pub_profile(r, chrom, start, L, 0, 0.0), np.nan) for r in (1, 2)}
    pm, pm0 = np.nanmean(np.vstack([p[1], p[2]]), 0), np.nanmean(np.vstack([p0[1], p0[2]]), 0)
    s, e, sid = windows[rec]
    dot = db[sid][1]
    w = window_spearman(om, pm, 100, 50, 15) if L >= 200 else np.array([])
    res[name] = {"record": rec, "orientation_reversed": best[0], "offset_check_best": best[1], "offset0_spearman": scan[(best[0], 0)],
                 "spearman_listed": spearman(om, pm), "spearman_missing_as_0": spearman(om, pm0),
                 "pearson_w95": pearson_winsor(om, pm), "rep_ours": spearman(o[1], o[2])[0], "rep_pub": spearman(p[1], p[2])[0],
                 "windows_100nt": {"n": len(w), "median": float(np.median(w)) if len(w) else None, "min": float(w.min()) if len(w) else None},
                 "auroc_ours": auroc(om[s - 1:e], dot), "auroc_pub_missing_as_0": auroc(pm0[s - 1:e], dot),
                 "cov_ours": coverage(om[s - 1:e], db[sid][0], readable_bases("00035")), "cov_pub": coverage(pm0[s - 1:e], db[sid][0], readable_bases("00035")),
                 "AC_positions": int(ac.sum()), "ours_values": int((~np.isnan(om)).sum()), "pub_listed": int((~np.isnan(pm)).sum())}
json.dump(res, open(os.path.join(HERE, "..", "results.json"), "w"), indent=1, default=float)
for k, r in res.items():
    print(k, json.dumps({a: (round(b, 3) if isinstance(b, float) else b) for a, b in r.items() if a != "record"}, default=lambda x: [round(float(y), 3) for y in x]))
