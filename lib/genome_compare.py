# Compare our per-replicate profiles on one genome record with published per-replicate (or pooled) profiles, and score both on rf-eval windows
import gzip
import numpy as np
from Bio import Align
from common import auroc, coverage, pearson_winsor, read_db, spearman, window_spearman


def onto(pseq, pv, seq):
    # published values -> our coordinates through a global alignment; returns values, aligned count, mismatches
    pseq, seq = pseq.upper().replace("U", "T"), seq.upper().replace("U", "T")
    aln = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-1, mismatch_score=-1).align(pseq, seq)[0]
    v, n, mism = np.full(len(seq), np.nan), 0, 0
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0):
            v[b0 + k] = pv[a0 + k]
            n += 1
            mism += pseq[a0 + k] != seq[b0 + k]
    return v, n, mism


def read_shapemapper(path, col="Norm_profile"):
    opener = gzip.open if path.endswith(".gz") else open
    seq, vals, head = [], [], None
    for line in opener(path, "rt"):
        f = line.rstrip("\n").split("\t")
        if head is None:
            head = f
            continue
        seq.append(f[1])
        vals.append(float(f[head.index(col)]))
    return "".join(seq), np.array(vals)


def compare(seq, ours, pub, rfeval=None, rec=None, mask=None):
    # ours, pub: {replicate: array on our coordinates}; pub may hold one pooled profile
    if mask is not None:
        ours = {r: np.where(mask, v, np.nan) for r, v in ours.items()}
        pub = {r: np.where(mask, v, np.nan) for r, v in pub.items()}
    L = len(seq)
    om, pm = np.nanmean(np.vstack(list(ours.values())), 0), np.nanmean(np.vstack(list(pub.values())), 0)
    scan = {k: spearman(om, np.roll(pm, k))[0] for k in range(-5, 6)}
    w = window_spearman(om, pm, 100, 50, 20)
    lows = []
    for s in range(0, L - 100 + 1, 50):
        r, n = spearman(om[s:s + 100], pm[s:s + 100])
        if n >= 20 and not np.isnan(r):
            lows.append((float(r), s + 1, n))
    pairs = lambda d: [spearman(d[a], d[b])[0] for a in d for b in d if a < b]
    res = {"length": L, "offset_check_best": max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1)),
           "ours_positions": {r: int((~np.isnan(v)).sum()) for r, v in ours.items()}, "ours_mean_positions": int((~np.isnan(om)).sum()),
           "pub_positions": {r: int((~np.isnan(v)).sum()) for r, v in pub.items()}, "pub_mean_positions": int((~np.isnan(pm)).sum()),
           "spearman": spearman(om, pm), "pearson_w95": pearson_winsor(om, pm),
           "per_replicate": {r: spearman(ours[r], pub[r] if r in pub else pm)[0] for r in ours},
           "rep_ours": pairs(ours), "rep_pub": pairs(pub),
           "windows_100nt": {"n": len(w), "median": float(np.median(w)), "q25": float(np.percentile(w, 25)),
                             "frac_gt_0.5": float((w > 0.5).mean()), "min": float(w.min())},
           "lowest_windows": sorted(lows)[:5],
           "only_ours": int((~np.isnan(om) & np.isnan(pm)).sum()), "only_pub": int((np.isnan(om) & ~np.isnan(pm)).sum()),
           "ends": {"ours_first_100": int((~np.isnan(om[:100])).sum()), "pub_first_100": int((~np.isnan(pm[:100])).sum()),
                    "ours_last_100": int((~np.isnan(om[-100:])).sum()), "pub_last_100": int((~np.isnan(pm[-100:])).sum())},
           "elements": []}
    if rfeval:
        db = read_db(rfeval + ".db")
        # readable bases: those our profile reports at >= 20% of the rate of its best-reported base (relative, so amplicons on long records work)
        up = np.array(list(seq.upper().replace("T", "U")))
        share = {b: np.isfinite(om[up == b]).mean() for b in "ACGU" if (up == b).any()}
        rb = {b for b, v in share.items() if v >= 0.2 * max(share.values())}
        for line in open(rfeval + ".windows.tsv"):
            if line.startswith("#"):
                continue
            r, s, e, sid = line.split()[:4]
            if r != rec or sid not in db or len(db[sid][1]) != int(e) - int(s) + 1:
                continue
            s, e = int(s), int(e)
            dot = db[sid][1]
            res["elements"].append({"structure": sid, "start": s, "end": e, "auroc_ours": auroc(om[s - 1:e], dot), "auroc_pub": auroc(pm[s - 1:e], dot),
                                    "auroc_ours_reps": [auroc(v[s - 1:e], dot) for v in ours.values()],
                                    "auroc_pub_reps": [auroc(v[s - 1:e], dot) for v in pub.values()],
                                    "spearman": spearman(om[s - 1:e], pm[s - 1:e], 10)[0],
                                    "n_ours": int((~np.isnan(om[s - 1:e])).sum()), "n_pub": int((~np.isnan(pm[s - 1:e])).sum()),
                                    "cov_ours": coverage(om[s - 1:e], db[sid][0], rb), "cov_pub": coverage(pm[s - 1:e], db[sid][0], rb)})
    return res


def show(name, res):
    r3 = lambda xs: [round(float(x), 3) for x in xs]
    print(f"== {name} len {res['length']} offset {res['offset_check_best']} rho {res['spearman'][0]:.3f} (n {res['spearman'][1]}) pearson {res['pearson_w95']:.3f}")
    print(f"   per-rep {r3(res['per_replicate'].values())} reps ours {r3(res['rep_ours'])} pub {r3(res['rep_pub'])}")
    print(f"   positions ours {res['ours_positions']} (mean {res['ours_mean_positions']}) pub {res['pub_positions']} (mean {res['pub_mean_positions']}) only ours {res['only_ours']} only pub {res['only_pub']} ends {res['ends']}")
    print(f"   windows {({k: round(v, 3) for k, v in res['windows_100nt'].items()})} lowest {[(round(a, 2), b) for a, b, _ in res['lowest_windows']]}")
    for el in res["elements"]:
        print(f"   {el['structure']:<28} {el['start']}-{el['end']} ours {el['auroc_ours']:.3f} pub {el['auroc_pub']:.3f} rho {el['spearman']:.3f} "
              f"n {el['n_ours']}/{el['n_pub']} reps ours {r3(el['auroc_ours_reps'])} pub {r3(el['auroc_pub_reps'])}")


def dump(res, path):
    import json
    json.dump(res, open(path, "w"), indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else float(x))
