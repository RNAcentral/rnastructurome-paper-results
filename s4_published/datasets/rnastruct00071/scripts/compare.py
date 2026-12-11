#!/usr/bin/env python3
# rnastruct00071: compare our M. acetivorans rRNA profiles (methanol group) with the published StructureFold2 reactivities (GSE229536, M_minus_M_plus)
import gzip, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml, spearman
from genome_compare import compare, dump, show
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00071")
RFE = os.path.join(REPO, "shared/data/references/release28/methanosarcina_acetivorans/rfeval/rrna_common")
PUB = os.path.join(HERE, "..", "published", "GSE229536_M_minus_M_plus_ln_nrm.react.txt.gz")
GROUP = "Methanosarcina_acetivorans_grown_on_methanol"
# molecule -> (our record, published copies from the three rRNA operons, matched by length)
MOLS = {"16S": ("URS0000835833_188937", ["gene_929", "gene_1667", "gene_4835"]),
        "23S": ("URS0000AB950E_188937", ["gene_930", "gene_1669", "gene_4834"]),
        "5S": ("URS00000DD7E9_188937", ["gene_931", "gene_1670", "gene_4833"])}

lines = gzip.open(PUB, "rt").read().split("\n")
pub = {lines[i].split("|")[1].replace("NC_003552.1_", ""): np.array([np.nan if x == "NA" else float(x) for x in lines[i + 1].split("\t")])
       for i in range(0, len(lines) - 1, 2) if lines[i]}


def place(pv, L, off):
    # published values onto our coordinates, shifted by off (our index = published index + off)
    v = np.full(L, np.nan)
    for i, x in enumerate(pv):
        if 0 <= i + off < L:
            v[i + off] = x
    return v


res = {}
for mol, (rec, copies) in MOLS.items():
    ours = {r: read_xml(f"{RES}/norm/{GROUP}_{r}/xml/{rec}.xml")[2] for r in (1, 2, 3)}
    seq = read_xml(f"{RES}/norm/{GROUP}_1/xml/{rec}.xml")[1]
    ac = np.array([b in "AC" for b in seq.upper()])
    om = np.nanmean(np.vstack(list(ours.values())), 0)
    scan = {}
    for c in copies:
        for off in range(-10, 11):
            scan[(c, off)] = spearman(np.where(ac, om, np.nan), np.where(ac, place(pub[c], len(seq), off), np.nan))[0]
    best = max(scan, key=lambda k: np.nan_to_num(scan[k], nan=-1))
    pv = place(pub[best[0]], len(seq), best[1])
    r = compare(seq, ours, {"pooled": pv}, RFE, rec, mask=ac)
    pub_ac = ~np.isnan(pv) & ac
    r.update({"record": rec, "published_copy": best[0], "offset": best[1], "published_length": len(pub[best[0]]),
              "copies_rho": {c: max(scan[(c, o)] for o in range(-10, 11) if not np.isnan(scan[(c, o)])) for c in copies},
              "pub_values_on_AC": int(pub_ac.sum()), "pub_values_on_GU": int((~np.isnan(pv) & ~ac).sum())})
    res[mol] = r
    show(f"00071 {mol} ({best[0]}, offset {best[1]})", r)
    print("   copies", {k: round(v, 3) for k, v in r["copies_rho"].items()}, "pub values A/C", r["pub_values_on_AC"], "G/U", r["pub_values_on_GU"])
dump(res, os.path.join(HERE, "..", "results.json"))
