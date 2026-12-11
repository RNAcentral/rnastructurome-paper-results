#!/usr/bin/env python3
# GSE275593 (yellow fever 17D, Asibi, Dakar in infected cells, 2A3 SHAPE-MaP): compare our rf-norm profiles with the authors' rf-norm XMLs; writes rnastruct<id>/results.json
import json, os, sys
import numpy as np
from Bio import Align
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(TOP, "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_xml, spearman, window_spearman, readable_bases
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28")
RFE = os.path.join(REPO, "shared/data/references/release28/yellow_fever_virus/rfeval/yellow_fever_elements")
PUB = os.path.join(HERE, "..", "published")
# dataset: (published stem, our genome record, sample group)
DATASETS = {"rnastruct00075": ("17D", "PX660172.1", "Yellow_fever_17D"),
            "rnastruct00105": ("Asibi", "AY640589.1", "Yellow_fever_Asibi"),
            "rnastruct00106": ("Dakar", "MN106242.1", "Yellow_fever_Dakar")}

db = read_db(RFE + ".db")
wins = [l.split()[:4] for l in open(RFE + ".windows.tsv") if not l.startswith("#")]
for ds, (stem, rec, group) in DATASETS.items():
    xml = {r: read_xml(f"{RES}/{ds}/norm/{group}_{r}/xml/{rec}.xml") for r in (1, 2)}
    seq = xml[1][1].upper().replace("U", "T")
    L = len(seq)
    o = {r: v[2] for r, v in xml.items()}
    p, info = {}, {}
    for r in (1, 2):
        _, pseq, pv = read_xml(f"{PUB}/GSE275593_{stem}_rep{r}.xml")
        pseq = pseq.upper().replace("U", "T")
        aln = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-1, mismatch_score=-1).align(pseq, seq)[0]
        v, n_al, mism = np.full(L, np.nan), 0, 0
        for (a0, a1), (b0, b1) in zip(*aln.aligned):
            for k in range(a1 - a0):
                v[b0 + k] = pv[a0 + k]
                n_al += 1
                mism += pseq[a0 + k] != seq[b0 + k]
        p[r] = v
        info = {"published_length": len(pseq), "aligned": n_al, "mismatches": mism}
    om, pm = np.nanmean(np.vstack([o[1], o[2]]), 0), np.nanmean(np.vstack([p[1], p[2]]), 0)
    scan = {k: spearman(om, np.roll(pm, k))[0] for k in range(-5, 6)}
    w = window_spearman(om, pm, 100, 50, 20)
    lows = []
    for s in range(0, L - 100 + 1, 50):
        r, n = spearman(om[s:s + 100], pm[s:s + 100])
        if n >= 20 and not np.isnan(r):
            lows.append((float(r), s + 1, n))
    res = {"record": rec, "length": L, **info, "offset_check_best": max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1)),
           "ours_positions": {r: int((~np.isnan(v)).sum()) for r, v in o.items()}, "pub_positions": {r: int((~np.isnan(v)).sum()) for r, v in p.items()},
           "spearman": spearman(om, pm), "pearson_w95": pearson_winsor(om, pm), "per_replicate": [spearman(o[r], p[r])[0] for r in (1, 2)],
           "rep_ours": spearman(o[1], o[2])[0], "rep_pub": spearman(p[1], p[2])[0],
           "windows_100nt": {"n": len(w), "median": float(np.median(w)), "q25": float(np.percentile(w, 25)),
                             "frac_gt_0.5": float((w > 0.5).mean()), "min": float(w.min())},
           "lowest_windows": sorted(lows)[:5],
           "ends": {"ours_first_100": int((~np.isnan(om[:100])).sum()), "pub_first_100": int((~np.isnan(pm[:100])).sum()),
                    "ours_last_100": int((~np.isnan(om[-100:])).sum()), "pub_last_100": int((~np.isnan(pm[-100:])).sum())},
           "elements": []}
    for r, s, e, sid in wins:
        if r != rec or sid not in db:
            continue
        s, e = int(s), int(e)
        dot = db[sid][1]
        res["elements"].append({"structure": sid, "start": s, "end": e, "auroc_ours": auroc(om[s - 1:e], dot), "auroc_pub": auroc(pm[s - 1:e], dot),
                                "auroc_ours_reps": [auroc(o[k][s - 1:e], dot) for k in (1, 2)], "auroc_pub_reps": [auroc(p[k][s - 1:e], dot) for k in (1, 2)],
                                "spearman": spearman(om[s - 1:e], pm[s - 1:e], 10)[0],
                                "n_ours": int((~np.isnan(om[s - 1:e])).sum()), "n_pub": int((~np.isnan(pm[s - 1:e])).sum()),
                                "cov_ours": coverage(om[s - 1:e], db[sid][0], readable_bases(ds)), "cov_pub": coverage(pm[s - 1:e], db[sid][0], readable_bases(ds))})
    os.makedirs(os.path.join(TOP, ds), exist_ok=True)
    json.dump(res, open(os.path.join(TOP, ds, "results.json"), "w"), indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else float(x))
    print(f"== {ds} {stem} {rec} len {L}/{info['published_length']} aligned {info['aligned']} mism {info['mismatches']} offset {res['offset_check_best']}")
    print(f"   rho {res['spearman'][0]:.3f} (n {res['spearman'][1]}) pearson {res['pearson_w95']:.3f} per-rep {[round(x, 3) for x in res['per_replicate']]} reps ours {res['rep_ours']:.3f} pub {res['rep_pub']:.3f}")
    print(f"   positions ours {res['ours_positions']} pub {res['pub_positions']} ends {res['ends']}")
    print(f"   windows {({k: round(v, 3) for k, v in res['windows_100nt'].items()})} lowest {[(round(a, 2), b) for a, b, _ in res['lowest_windows']]}")
    for el in res["elements"]:
        print(f"   {el['structure']} {el['start']}-{el['end']} ours {el['auroc_ours']:.3f} pub {el['auroc_pub']:.3f} rho {el['spearman']:.3f} n {el['n_ours']}/{el['n_pub']} "
              f"reps ours {[round(x, 3) for x in el['auroc_ours_reps']]} pub {[round(x, 3) for x in el['auroc_pub_reps']]}")
