#!/usr/bin/env python3
# rnastruct00136: compare our rf-norm profiles on AF404756.1 with the published ShapeMapper profiles (GSE228446), per cell line (C6/36 mosquito, Vero)
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml
from genome_compare import compare, dump, onto, read_shapemapper, show
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00136")
RFE = os.path.join(REPO, "shared/data/references/release28/west_nile_virus/rfeval/west_nile_elements")
PUB = os.path.join(HERE, "..", "published")
REC = "AF404756.1"

out = {}
for cell in ("C636", "Vero"):
    xml = {r: read_xml(f"{RES}/norm/West_Nile_NY99_{cell}_{r}/xml/{REC}.xml") for r in (1, 2)}
    seq = xml[1][1]
    pub, align = {}, {}
    for r in (1, 2):
        pseq, pv = read_shapemapper(f"{PUB}/GSE228446_West_Nile_virus_{cell}_Rep{r}_profile.txt.gz")
        pub[r], n, mism = onto(pseq, pv, seq)
        align[r] = {"published_length": len(pseq), "aligned": n, "mismatches": mism}
    out[cell] = compare(seq, {r: v[2] for r, v in xml.items()}, pub, RFE, REC)
    out[cell]["alignment"] = align
    show(f"rnastruct00136 {cell}", out[cell])
    print("  ", align)
dump(out, os.path.join(HERE, "..", "results.json"))
