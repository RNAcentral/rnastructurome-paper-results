#!/usr/bin/env python3
# rnastruct00140: compare our 16S rRNA rf-norm profiles with the published ShapeMapper DMS rates (Sengupta et al. 2019, S1 Data)
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import auroc, coverage, pearson_winsor, read_db, read_xlsx, read_xml, readable_bases, spearman, window_spearman
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00140")
REF = os.path.join(REPO, "shared/data/references/release28/escherichia_coli/rfeval/rrna_common.db")
XLSX = os.path.join(HERE, "..", "published", "si", "Supporting_Information", "S1_Data.xlsx")
REC, OFF = "URS0000801AEA_511145", 2
GROUPS = {"Extracted RNA": "Escherichia_coli_K-12_invitro", "In Cell RNA (untreated)": "Escherichia_coli_K-12",
          "In cell Rif": "Escherichia_coli_K-12_Rif", "In cell RifSpc": "Escherichia_coli_K-12_Rif_Spc"}

seq16, dot16 = read_db(REF)["NC_000913.3__16S_rRNA"]
L = len(seq16)
ac = np.array([b in "AC" for b in seq16.upper()])
sheets = read_xlsx(XLSX)


def published(rows):
    reps = {1: np.full(L, np.nan), 2: np.full(L, np.nan)}
    for r in rows[3:]:
        for rep, c in ((1, 0), (2, 3)):
            if len(r) > c + 2 and isinstance(r[c], float) and r[c + 1] is not None and r[c + 2] is not None and 1 <= r[c] <= L:
                reps[rep][int(r[c]) - 1] = float(r[c + 1]) - float(r[c + 2])
    for v in reps.values():
        v[(v == 0) & ~ac] = np.nan  # ShapeMapper writes 0 for uncovered and excluded positions
    return reps


def ours(group):
    out = {}
    for rep in (1, 2):
        v = read_xml(f"{RES}/norm/{group}_{rep}/xml/{REC}.xml")[2]
        out[rep] = v[OFF:OFF + L]
    return out


res = {}
for sheet, group in GROUPS.items():
    p, o = published(sheets[sheet]), ours(group)
    pm, om = np.nanmean(np.vstack([p[1], p[2]]), 0), np.nanmean(np.vstack([o[1], o[2]]), 0)
    acm = lambda v: np.where(ac, v, np.nan)
    w = window_spearman(acm(om), acm(pm), 100, 50, 15)
    res[group] = {
        "published_sheet": sheet,
        "spearman_AC": spearman(acm(om), acm(pm)),
        "spearman_all": spearman(om, pm),
        "pearson_w95_AC": pearson_winsor(acm(om), acm(pm)),
        "ours_rep_AC": spearman(acm(o[1]), acm(o[2]))[0],
        "pub_rep_AC": spearman(acm(p[1]), acm(p[2]))[0],
        "windows_100nt_AC": {"n": len(w), "median": float(np.median(w)), "min": float(w.min())},
        "auroc_AC_ours": auroc(acm(om), dot16), "auroc_AC_pub": auroc(acm(pm), dot16),
        "positions_AC": {"ours": int((~np.isnan(acm(om))).sum()), "pub": int((~np.isnan(acm(pm))).sum()), "of": int(ac.sum())},
        "cov_ours": coverage(acm(om), seq16, readable_bases("00140")), "cov_pub": coverage(acm(pm), seq16, readable_bases("00140")),
    }
json.dump(res, open(os.path.join(HERE, "..", "results.json"), "w"), indent=1, default=float)
for g, r in res.items():
    print(f"{g:34s} rho_AC={r['spearman_AC'][0]:.3f} (n={r['spearman_AC'][1]}) rho_all={r['spearman_all'][0]:.3f} pearson={r['pearson_w95_AC']:.3f} "
          f"rep ours={r['ours_rep_AC']:.3f} pub={r['pub_rep_AC']:.3f} win_med={r['windows_100nt_AC']['median']:.2f} min={r['windows_100nt_AC']['min']:.2f} "
          f"AUROC ours={r['auroc_AC_ours']:.3f} pub={r['auroc_AC_pub']:.3f} pos={r['positions_AC']}")
