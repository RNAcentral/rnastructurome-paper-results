#!/usr/bin/env python3
# GSE279203 (SARS-CoV-2 WT, Alpha, Beta, Delta, Omicron XBB in infected cells, NAI SHAPE-MaP): compare our rf-norm profiles with the authors' .map profiles; writes rnastruct<id>/results.json
import gzip, json, os, sys
import numpy as np
from Bio import Align
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(TOP, "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_xml, spearman, window_spearman, readable_bases
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28")
RFE = os.path.join(REPO, "shared/data/references/release28/sars_cov_2/rfeval/sars2_elements")
PUB = os.path.join(HERE, "..", "published")
# dataset: (published .map, our genome record, sample group)
DATASETS = {"rnastruct00072": ("WT", "NC_045512.2", "SARS-CoV-2_WT"),
            "rnastruct00101": ("ALPHA", "EPI_ISL_754083", "SARS-CoV-2_Alpha"),
            "rnastruct00102": ("BETA", "EPI_ISL_1173248", "SARS-CoV-2_Beta"),
            "rnastruct00103": ("DELTA", "EPI_ISL_2621925", "SARS-CoV-2_Delta"),
            "rnastruct00104": ("XBB", "EPI_ISL_14917728", "SARS-CoV-2_Omicron_XBB")}


def read_map(path):
    # .map: position, reactivity (-999 = no value), stderr, base
    seq, vals = [], []
    for line in gzip.open(path, "rt"):
        f = line.split()
        v = float(f[1])
        vals.append(np.nan if v == -999 else v)
        seq.append(f[3].upper().replace("U", "T"))
    return "".join(seq), np.array(vals)


db = read_db(RFE + ".db")
wins = [l.split()[:4] for l in open(RFE + ".windows.tsv") if not l.startswith("#")]
for ds, (var, rec, group) in DATASETS.items():
    xml = {r: read_xml(f"{RES}/{ds}/norm/{group}_{r}/xml/{rec}.xml") for r in (1, 2)}
    seq = xml[1][1].upper().replace("U", "T")
    L = len(seq)
    o = {r: v[2] for r, v in xml.items()}
    om = np.nanmean(np.vstack([o[1], o[2]]), 0)
    pseq, pv = read_map(f"{PUB}/GSE279203_{var}.map.gz")
    aln = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-1, mismatch_score=-1).align(pseq, seq)[0]
    p, n_al, mism = np.full(L, np.nan), 0, 0
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0):
            p[b0 + k] = pv[a0 + k]
            n_al += 1
            mism += pseq[a0 + k] != seq[b0 + k]
    scan = {k: spearman(om, np.roll(p, k))[0] for k in range(-5, 6)}
    w = window_spearman(om, p, 100, 50, 20)
    lows = []
    for s in range(0, L - 100 + 1, 50):
        r, n = spearman(om[s:s + 100], p[s:s + 100])
        if n >= 20 and not np.isnan(r):
            lows.append((float(r), s + 1, n))
    res = {"published": var, "record": rec, "length": L, "published_length": len(pseq), "aligned": n_al, "mismatches": mism,
           "offset_check_best": max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1)),
           "ours_positions": {r: int((~np.isnan(v)).sum()) for r, v in o.items()}, "ours_mean_positions": int((~np.isnan(om)).sum()),
           "pub_positions": int((~np.isnan(p)).sum()), "pub_positions_own_coords": int((~np.isnan(pv)).sum()),
           "spearman": spearman(om, p), "pearson_w95": pearson_winsor(om, p), "per_replicate_vs_pub": [spearman(o[r], p)[0] for r in (1, 2)],
           "ours_rep1_vs_rep2": spearman(o[1], o[2])[0],
           "windows_100nt": {"n": len(w), "median": float(np.median(w)), "q25": float(np.percentile(w, 25)),
                             "frac_gt_0.5": float((w > 0.5).mean()), "min": float(w.min())},
           "lowest_windows": sorted(lows)[:5],
           "ends": {"ours_first_100": int((~np.isnan(om[:100])).sum()), "pub_first_100": int((~np.isnan(p[:100])).sum()),
                    "ours_last_100": int((~np.isnan(om[-100:])).sum()), "pub_last_100": int((~np.isnan(p[-100:])).sum())},
           # positions only one side reports
           "only_ours": int((~np.isnan(om) & np.isnan(p)).sum()), "only_pub": int((np.isnan(om) & ~np.isnan(p)).sum()),
           "elements": []}
    for r, s, e, sid in wins:
        if r != rec or sid not in db:
            continue
        s, e = int(s), int(e)
        dot = db[sid][1]
        if len(dot) != e - s + 1:
            continue
        res["elements"].append({"structure": sid, "start": s, "end": e, "auroc_ours": auroc(om[s - 1:e], dot), "auroc_pub": auroc(p[s - 1:e], dot),
                                "auroc_ours_reps": [auroc(o[k][s - 1:e], dot) for k in (1, 2)], "spearman": spearman(om[s - 1:e], p[s - 1:e], 10)[0],
                                "n_ours": int((~np.isnan(om[s - 1:e])).sum()), "n_pub": int((~np.isnan(p[s - 1:e])).sum()),
                                "cov_ours": coverage(om[s - 1:e], db[sid][0], readable_bases(ds)), "cov_pub": coverage(p[s - 1:e], db[sid][0], readable_bases(ds))})
    os.makedirs(os.path.join(TOP, ds), exist_ok=True)
    json.dump(res, open(os.path.join(TOP, ds, "results.json"), "w"), indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else float(x))
    print(f"== {ds} {var} {rec} len {L}/{len(pseq)} aligned {n_al} mism {mism} offset {res['offset_check_best']}")
    print(f"   rho {res['spearman'][0]:.3f} (n {res['spearman'][1]}) pearson {res['pearson_w95']:.3f} per-rep {[round(x, 3) for x in res['per_replicate_vs_pub']]} our reps {res['ours_rep1_vs_rep2']:.3f}")
    print(f"   positions ours {res['ours_positions']} mean {res['ours_mean_positions']} pub {res['pub_positions']} only ours {res['only_ours']} only pub {res['only_pub']} ends {res['ends']}")
    print(f"   windows {({k: round(v, 3) for k, v in res['windows_100nt'].items()})} lowest {[(round(a, 2), b) for a, b, _ in res['lowest_windows']]}")
    for el in res["elements"]:
        print(f"   {el['structure']:<28} {el['start']}-{el['end']} ours {el['auroc_ours']:.3f} pub {el['auroc_pub']:.3f} rho {el['spearman']:.3f} n {el['n_ours']}/{el['n_pub']} reps {[round(x, 3) for x in el['auroc_ours_reps']]}")
