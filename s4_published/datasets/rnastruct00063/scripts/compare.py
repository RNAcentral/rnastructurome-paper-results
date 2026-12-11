#!/usr/bin/env python3
# rnastruct00063: compare our human rRNA rf-norm profiles with the published DMS-MaPseq reactivities (GSE247244, HEK293 37 °C)
import gzip, json, os, sys
import numpy as np
from Bio import Align
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, readable_bases, spearman, window_spearman
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00063")
RFE = os.path.join(REPO, "shared/data/references/release28/homo_sapiens/rfeval")
PUB = os.path.join(HERE, "..", "published")
FILES = {1: "GSM9050879_HEK_37C_DMS_1_norm.wig.gz", 2: "GSM9050880_HEK_37C_DMS_2_norm.wig.gz"}
# molecule -> (our rf-eval structure id, published chrom, RefSeq FASTA the published positions are on)
MOLS = {"18S": ("URS0000ABD879_9606.1785618__18S_rRNA", "18S", "NR_003286.4.fa"),
        "28S": ("URS0000ABD87F_9606.1800971__28S_rRNA", "28S", "NR_003287.4.fa")}

windows = {l.split()[3]: (l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(f"{RFE}/rrna_common.windows.tsv") if not l.startswith("#")}
db = read_db(f"{RFE}/rrna_common.db")


def read_pub(path):
    d, c = {}, None
    for line in gzip.open(path, "rt"):
        if line.startswith("variableStep"):
            c = line.split("chrom=")[1].strip()
        elif line[0].isdigit():
            p, v = line.split()
            d[(c, int(p))] = float(v)
    return d


def ref_to_ours(ref, ours):
    # 1-based RefSeq position -> 0-based position in our molecule, aligned positions only
    aln = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-1, mismatch_score=-1).align(ref, ours)[0]
    m = {}
    for (r0, r1), (o0, o1) in zip(*aln.aligned):
        for k in range(r1 - r0):
            m[r0 + k + 1] = o0 + k
    return m


pub = {r: read_pub(os.path.join(PUB, f)) for r, f in FILES.items()}
res = {}
for name, (sid, chrom, fa) in MOLS.items():
    rec, s, e = windows[sid]
    seq, dot = db[sid]
    L = e - s + 1
    ac = np.array([b in "AC" for b in seq])
    # our wig holds every transcript, so read only this record's block
    o = {}
    for r in (1, 2):
        full = np.full(e, np.nan)
        on = False
        for line in open(f"{RES}/norm/HEK293_{r}/wiggle/HEK293_{r}.wig"):
            if line.startswith("variableStep"):
                on = line.split("chrom=")[1].split()[0] == rec
            elif on and line[0].isdigit():
                p, v = line.split()
                if int(p) <= e:
                    full[int(p) - 1] = float(v)
        o[r] = np.where(ac, full[s - 1:e], np.nan)
    om = np.nanmean(np.vstack([o[1], o[2]]), 0)
    ref = "".join(l.strip() for l in open(os.path.join(PUB, fa)) if not l.startswith(">"))
    m = ref_to_ours(ref, seq.replace("U", "T"))
    p = {}
    for r in (1, 2):
        v = np.full(L, np.nan)
        for rp, op in m.items():
            if (chrom, rp) in pub[r]:
                v[op] = pub[r][(chrom, rp)]
        p[r] = np.where(ac, v, np.nan)
    pm = np.nanmean(np.vstack([p[1], p[2]]), 0)
    scan = {k: spearman(om, np.roll(pm, k))[0] for k in range(-5, 6)}
    w = window_spearman(om, pm, 100, 50, 15)
    res[name] = {"structure": sid, "offset_check_best": max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1)),
                 "spearman": spearman(om, pm), "pearson_w95": pearson_winsor(om, pm),
                 "rep_ours": spearman(o[1], o[2])[0], "rep_pub": spearman(p[1], p[2])[0],
                 "windows_100nt": {"n": len(w), "median": float(np.median(w)), "min": float(w.min())},
                 "auroc_ours": auroc(om, dot), "auroc_pub": auroc(pm, dot),
                 "auroc_ours_reps": [auroc(o[r], dot) for r in (1, 2)], "auroc_pub_reps": [auroc(p[r], dot) for r in (1, 2)],
                 "AC_positions": int(ac.sum()), "ours_values": int((~np.isnan(om)).sum()), "pub_values": int((~np.isnan(pm)).sum()),
                 "ours_values_reps": [int((~np.isnan(o[r])).sum()) for r in (1, 2)],
                 "cov_ours": coverage(om, seq, readable_bases("00063")), "cov_pub": coverage(pm, seq, readable_bases("00063"))}
json.dump(res, open(os.path.join(HERE, "..", "results.json"), "w"), indent=1, default=float)
for k, r in res.items():
    print(k, json.dumps({a: (round(b, 3) if isinstance(b, float) else b) for a, b in r.items() if a != "structure"}, default=lambda x: [round(float(y), 3) for y in x]))
