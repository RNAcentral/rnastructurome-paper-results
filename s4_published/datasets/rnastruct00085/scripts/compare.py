#!/usr/bin/env python3
# rnastruct00085: compare our E. coli rRNA profiles (in-cell DMS, TGIRT-III 55 C) with the published ShapeMapper norm_reactivity (GSE254895 DMS_tgirt55 repA-C)
import gzip, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml, spearman
from genome_compare import compare, dump, onto, show
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00085")
RFE = os.path.join(REPO, "shared/data/references/release28/escherichia_coli/rfeval/rrna_common")
PUB = os.path.join(HERE, "..", "published")
FILES = {"A": "GSM8059914_DMS_tgirt55_filtrepA_profile.txt.gz", "B": "GSM8059915_DMS_tgirt55_filtrepB_profile.txt.gz",
         "C": "GSM8059916_DMS_tgirt55_filtrepC_profile.txt.gz"}
MOLS = {"16S": "URS0000801AEA_511145", "23S": "URS0000763AE7_511145", "5S": "URS0000049E57_511145"}


def read_profile(path):
    # {RNA: (sequence, norm_reactivity)}
    out, head = {}, None
    for line in gzip.open(path, "rt"):
        f = line.rstrip("\n").split("\t")
        if head is None:
            head = f
            continue
        s, v = out.setdefault(f[0], ([], []))
        s.append(f[2])
        v.append(np.nan if f[head.index("norm_reactivity")] in ("NA", "nan", "") else float(f[head.index("norm_reactivity")]))
    return {k: ("".join(s), np.array(v)) for k, (s, v) in out.items()}


prof = {r: read_profile(os.path.join(PUB, f)) for r, f in FILES.items()}
res = {}
for mol, rec in MOLS.items():
    ours = {r: read_xml(f"{RES}/norm/Escherichia_coli_{r}/xml/{rec}.xml")[2] for r in (1, 2, 3)}
    seq = read_xml(f"{RES}/norm/Escherichia_coli_1/xml/{rec}.xml")[1]
    ac = np.array([b in "AC" for b in seq.upper()])
    pub, aln = {}, None
    for r, p in prof.items():
        pseq, pv = p[mol]
        pub[r], n, mism = onto(pseq, pv, seq)
        aln = (len(pseq), n, mism)
    r = compare(seq, ours, pub, RFE, rec, mask=ac)
    r["replicate_matrix"] = {f"{o}-{p}": spearman(np.where(ac, ours[o], np.nan), np.where(ac, pub[p], np.nan))[0] for o in ours for p in pub}
    r.update({"record": rec, "published_length": aln[0], "aligned": aln[1], "mismatches": aln[2]})
    res[mol] = r
    show(f"00085 {mol}", r)
    print("   published", aln, "matrix", {k: round(v, 3) for k, v in r["replicate_matrix"].items()})
dump(res, os.path.join(HERE, "..", "results.json"))
