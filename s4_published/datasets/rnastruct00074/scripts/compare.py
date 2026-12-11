#!/usr/bin/env python3
# rnastruct00074: compare our rf-norm profiles on MK584552.1 with the published in-cell NAI SHAPE-MaP rf-norm XMLs (GSE271098)
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml
from genome_compare import compare, dump, onto, show
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00074")
RFE = os.path.join(REPO, "shared/data/references/release28/porcine_epidemic_diarrhea_virus/rfeval/pedv_elements")
PUB = os.path.join(HERE, "..", "published")
REC = "MK584552.1"

xml = {r: read_xml(f"{RES}/norm/Porcine_epidemic_diarrhea_virus_AJ1102_{r}/xml/{REC}.xml") for r in (1, 2)}
seq = xml[1][1]
pub, align = {}, {}
for r in (1, 2):
    _, pseq, pv = read_xml(f"{PUB}/GSE271098_PEDV_SHAPE_reactivity_incell_rep{r}.xml")
    pub[r], n, mism = onto(pseq, pv, seq)
    align[r] = {"published_length": len(pseq), "aligned": n, "mismatches": mism}
res = compare(seq, {r: v[2] for r, v in xml.items()}, pub, RFE, REC)
res["alignment"] = align
dump(res, os.path.join(HERE, "..", "results.json"))
show("rnastruct00074", res)
print(align)
