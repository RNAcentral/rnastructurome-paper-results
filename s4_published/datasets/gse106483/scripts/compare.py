#!/usr/bin/env python3
# GSE106483 (dengue 1-4, Zika MR766/BeH815744/H/PF/2013 in virions, NAI-MaP): compare our rf-norm profiles with the authors' ShapeMapper 1.2 profiles; writes rnastruct<id>/results.json
import json, os, sys
import numpy as np
from Bio import Align
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(TOP, "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_xml, spearman, window_spearman, readable_bases
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28")
REFS = os.path.join(REPO, "shared/data/references/release28")
PUB = os.path.join(HERE, "..", "published")
# dataset: (published folder, our genome record, sample group, number of replicates, rf-eval set or None)
DATASETS = {"rnastruct00046": ("DEN1", "EU081230.1", "Dengue_EDEN2402", 2, "dengue_virus/rfeval/dengue_elements"),
            "rnastruct00047": ("DEN2", "EU081177.1", "Dengue_EDEN3295", 2, "dengue_virus/rfeval/dengue_elements"),
            "rnastruct00048": ("DEN3", "EU081190.1", "Dengue_EDEN863", 2, "dengue_virus/rfeval/dengue_elements"),
            "rnastruct00049": ("DEN4", "GQ398256.1", "Dengue_EDEN2270", 2, "dengue_virus/rfeval/dengue_elements"),
            "rnastruct00051": ("ZAFR", "AY632535.2", "Zika_MR766", 3, "zika_virus/rfeval/zikv_elements"),
            "rnastruct00052": ("ZBRA", "KU365780.1", "Zika_BeH815744", 3, None),
            "rnastruct00053": ("ZILM", "KJ776791.2", "Zika_HPF2013", 3, "zika_virus/rfeval/zikv_elements")}


def read_pub(folder):
    # ShapeMapper 1.2 .tab: sequence and normalised reactivity (-999 = no value)
    seq, vals = [], []
    for i, line in enumerate(open(f"{PUB}/{folder}/reactivity_profiles/{folder}.tab")):
        if i == 0:
            continue
        f = line.rstrip("\n").split("\t")
        seq.append(f[1])
        v = float(f[13])
        vals.append(np.nan if v == -999 else v)
    return "".join(seq).upper(), np.array(vals)


def pub_to_ours(ref, ours):
    aln = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-1, mismatch_score=-1).align(ref, ours)[0]
    m = {}
    for (r0, r1), (o0, o1) in zip(*aln.aligned):
        for k in range(r1 - r0):
            m[r0 + k] = o0 + k
    return m


for ds, (folder, rec, group, nrep, rset) in DATASETS.items():
    ours = {r: read_xml(f"{RES}/{ds}/norm/{group}_{r}/xml/{rec}.xml") for r in range(1, nrep + 1)}
    seq = ours[1][1].upper().replace("U", "T")
    L = len(seq)
    o = {r: v[2] for r, v in ours.items()}
    om = np.nanmean(np.vstack(list(o.values())), 0)
    pseq, pv = read_pub(folder)
    m = pub_to_ours(pseq, seq)
    p = np.full(L, np.nan)
    for i, j in m.items():
        p[j] = pv[i]
    scan = {k: spearman(om, np.roll(p, k))[0] for k in range(-5, 6)}
    w = window_spearman(om, p, 100, 50, 20)
    reps = [spearman(o[a], o[b])[0] for a in o for b in o if a < b]
    res = {"published": folder, "record": rec, "length": L, "published_length": len(pseq), "aligned": len(m),
           "mismatches": sum(pseq[i] != seq[j] for i, j in m.items()), "offset_check_best": max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1)),
           "ours_positions": {r: int((~np.isnan(v)).sum()) for r, v in o.items()}, "ours_mean_positions": int((~np.isnan(om)).sum()),
           "pub_positions": int((~np.isnan(p)).sum()),
           "spearman": spearman(om, p), "pearson_w95": pearson_winsor(om, p),
           "per_replicate_vs_pub": {r: spearman(v, p)[0] for r, v in o.items()},
           "ours_replicates": reps, "ours_replicates_median": float(np.median(reps)),
           "windows_100nt": {"n": len(w), "median": float(np.median(w)), "q25": float(np.percentile(w, 25)),
                             "frac_gt_0.5": float((w > 0.5).mean()), "min": float(w.min())},
           "ends": {"ours_first_100": int((~np.isnan(om[:100])).sum()), "pub_first_100": int((~np.isnan(p[:100])).sum()),
                    "ours_last_100": int((~np.isnan(om[-100:])).sum()), "pub_last_100": int((~np.isnan(p[-100:])).sum())},
           "elements": []}
    # lowest windows, to say where the profiles disagree
    lows = []
    for s in range(0, L - 100 + 1, 50):
        r, n = spearman(om[s:s + 100], p[s:s + 100])
        if n >= 20 and not np.isnan(r):
            lows.append((float(r), s + 1, n))
    res["lowest_windows"] = sorted(lows)[:5]
    if rset:
        db = read_db(f"{REFS}/{rset}.db")
        for line in open(f"{REFS}/{rset}.windows.tsv"):
            if line.startswith("#"):
                continue
            r, s, e, sid = line.split()[:4]
            if r != rec or sid not in db:
                continue
            s, e = int(s), int(e)
            dot = db[sid][1]
            res["elements"].append({"structure": sid, "start": s, "end": e, "auroc_ours": auroc(om[s - 1:e], dot), "auroc_pub": auroc(p[s - 1:e], dot),
                                    "auroc_ours_reps": [auroc(v[s - 1:e], dot) for v in o.values()],
                                    "spearman": spearman(om[s - 1:e], p[s - 1:e], 10)[0],
                                    "n_ours": int((~np.isnan(om[s - 1:e])).sum()), "n_pub": int((~np.isnan(p[s - 1:e])).sum()),
                                    "cov_ours": coverage(om[s - 1:e], db[sid][0], readable_bases(ds)), "cov_pub": coverage(p[s - 1:e], db[sid][0], readable_bases(ds))})
    os.makedirs(os.path.join(TOP, ds), exist_ok=True)
    json.dump(res, open(os.path.join(TOP, ds, "results.json"), "w"), indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else float(x))
    print(f"== {ds} {folder} {rec} len {L}/{len(pseq)} aligned {len(m)} mism {res['mismatches']} offset {res['offset_check_best']}")
    print(f"   rho {res['spearman'][0]:.3f} (n {res['spearman'][1]}) pearson {res['pearson_w95']:.3f} per-rep {[round(x, 3) for x in res['per_replicate_vs_pub'].values()]} "
          f"our reps {[round(x, 3) for x in reps]}")
    print(f"   positions ours {res['ours_positions']} mean {res['ours_mean_positions']} pub {res['pub_positions']} ends {res['ends']}")
    print(f"   windows median {res['windows_100nt']['median']:.3f} q25 {res['windows_100nt']['q25']:.3f} >0.5 {res['windows_100nt']['frac_gt_0.5']:.3f} lowest {[(round(a, 2), b) for a, b, _ in res['lowest_windows']]}")
    for el in res["elements"]:
        print(f"   {el['structure']:<22} {el['start']}-{el['end']} ours {el['auroc_ours']:.3f} pub {el['auroc_pub']:.3f} rho {el['spearman']:.3f} n {el['n_ours']}/{el['n_pub']} reps {[round(x, 3) for x in el['auroc_ours_reps']]}")
