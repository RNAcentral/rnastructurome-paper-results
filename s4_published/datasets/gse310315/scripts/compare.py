#!/usr/bin/env python3
# GSE310315 (murine norovirus CW3 in BV-2 cells; 2A3 SHAPE-MaP and fbDMS-MaP): compare our rf-norm profiles with the authors' ShapeMapper 2.2 profiles; writes rnastruct<id>/results.json
import gzip, json, os, sys
import numpy as np
from Bio import Align
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(TOP, "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_xml, spearman, window_spearman, readable_bases
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28")
RFE = os.path.join(REPO, "shared/data/references/release28/murine_norovirus/rfeval/norovirus_elements")
PUB = os.path.join(HERE, "..", "published")
REC, GROUP = "EF014462.1", "Murine_norovirus_CW3"
# dataset: (published file stem, base groups to report separately)
DATASETS = {"rnastruct00097": ("SHAPE", {"all": "ACGT"}),
            "rnastruct00098": ("fbDMS", {"all": "ACGT", "AC": "AC", "GU": "GT"})}


def read_pub(path):
    seq, vals = [], []
    for i, line in enumerate(gzip.open(path, "rt")):
        if i == 0:
            continue
        f = line.rstrip("\n").split("\t")
        seq.append(f[1].upper().replace("U", "T"))
        vals.append(float(f[27]))
    return "".join(seq), np.array(vals)


db = read_db(RFE + ".db")
wins = [l.split()[:4] for l in open(RFE + ".windows.tsv") if not l.startswith("#")]
for ds, (stem, groups) in DATASETS.items():
    o = {r: read_xml(f"{RES}/{ds}/norm/{GROUP}_{r}/xml/{REC}.xml") for r in (1, 2)}
    seq = o[1][1].upper().replace("U", "T")
    L = len(seq)
    o = {r: v[2] for r, v in o.items()}
    p = {}
    for r in (1, 2):
        pseq, pv = read_pub(f"{PUB}/GSE310315_shapemapper_MNV_{stem}-structure_rep{r}_profile.txt.gz")
        aln = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-1, mismatch_score=-1).align(pseq, seq)[0]
        v = np.full(L, np.nan)
        mism = 0
        for (a0, a1), (b0, b1) in zip(*aln.aligned):
            for k in range(a1 - a0):
                v[b0 + k] = pv[a0 + k]
                mism += pseq[a0 + k] != seq[b0 + k]
        p[r] = v
    om, pm = np.nanmean(np.vstack([o[1], o[2]]), 0), np.nanmean(np.vstack([p[1], p[2]]), 0)
    scan = {k: spearman(om, np.roll(pm, k))[0] for k in range(-5, 6)}
    res = {"record": REC, "length": L, "published_length": len(pseq), "mismatches": mism,
           "offset_check_best": max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1)),
           "ours_positions": {r: int((~np.isnan(v)).sum()) for r, v in o.items()}, "pub_positions": {r: int((~np.isnan(v)).sum()) for r, v in p.items()},
           "ends": {"ours_first_100": int((~np.isnan(om[:100])).sum()), "pub_first_100": int((~np.isnan(pm[:100])).sum()),
                    "ours_last_100": int((~np.isnan(om[-100:])).sum()), "pub_last_100": int((~np.isnan(pm[-100:])).sum())},
           "groups": {}, "elements": []}
    for g, bases in groups.items():
        mask = np.array([b in bases for b in seq])
        f = lambda x: np.where(mask, x, np.nan)
        w = window_spearman(f(om), f(pm), 100, 50, 20)
        res["groups"][g] = {"spearman": spearman(f(om), f(pm)), "pearson_w95": pearson_winsor(f(om), f(pm)),
                            "per_replicate": [spearman(f(o[r]), f(p[r]))[0] for r in (1, 2)],
                            "rep_ours": spearman(f(o[1]), f(o[2]))[0], "rep_pub": spearman(f(p[1]), f(p[2]))[0],
                            "windows_100nt": {"n": len(w), "median": float(np.median(w)), "q25": float(np.percentile(w, 25)),
                                              "frac_gt_0.5": float((w > 0.5).mean()), "min": float(w.min())}}
        for rec, s, e, sid in wins:
            if rec != REC or sid not in db:
                continue
            s, e = int(s), int(e)
            dot = db[sid][1]
            res["elements"].append({"structure": sid, "bases": g, "start": s, "end": e, "auroc_ours": auroc(f(om)[s - 1:e], dot), "auroc_pub": auroc(f(pm)[s - 1:e], dot),
                                    "auroc_ours_reps": [auroc(f(o[r])[s - 1:e], dot) for r in (1, 2)], "auroc_pub_reps": [auroc(f(p[r])[s - 1:e], dot) for r in (1, 2)],
                                    "spearman": spearman(f(om)[s - 1:e], f(pm)[s - 1:e], 10)[0],
                                    "n_ours": int((~np.isnan(f(om)[s - 1:e])).sum()), "n_pub": int((~np.isnan(f(pm)[s - 1:e])).sum()),
                                    "cov_ours": coverage(om[s - 1:e], db[sid][0], readable_bases(ds)), "cov_pub": coverage(pm[s - 1:e], db[sid][0], readable_bases(ds))})
    lows = []
    for s in range(0, L - 100 + 1, 50):
        r, n = spearman(om[s:s + 100], pm[s:s + 100])
        if n >= 20 and not np.isnan(r):
            lows.append((float(r), s + 1, n))
    res["lowest_windows"] = sorted(lows)[:5]
    os.makedirs(os.path.join(TOP, ds), exist_ok=True)
    json.dump(res, open(os.path.join(TOP, ds, "results.json"), "w"), indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else float(x))
    print(f"== {ds} {stem} len {L}/{len(pseq)} mism {mism} offset {res['offset_check_best']} pos ours {res['ours_positions']} pub {res['pub_positions']} ends {res['ends']}")
    for g, d in res["groups"].items():
        print(f"   {g}: rho {d['spearman'][0]:.3f} (n {d['spearman'][1]}) pearson {d['pearson_w95']:.3f} per-rep {[round(x, 3) for x in d['per_replicate']]} "
              f"reps ours {d['rep_ours']:.3f} pub {d['rep_pub']:.3f} windows {({k: round(v, 3) for k, v in d['windows_100nt'].items()})}")
    print("   lowest", [(round(a, 2), b) for a, b, _ in res["lowest_windows"]])
    for el in res["elements"]:
        print(f"   {el['structure']} [{el['bases']}] {el['start']}-{el['end']} ours {el['auroc_ours']:.3f} pub {el['auroc_pub']:.3f} rho {el['spearman']:.3f} n {el['n_ours']}/{el['n_pub']} "
              f"reps ours {[round(x, 3) for x in el['auroc_ours_reps']]} pub {[round(x, 3) for x in el['auroc_pub_reps']]}")
