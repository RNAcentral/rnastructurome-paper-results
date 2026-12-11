#!/usr/bin/env python3
# rnastruct00119: compare our rf-norm profile on AF324493.2 with the published FSE amplicon counts (GSE244468 RC files: DMS minus untreated mutation rate)
import os, struct, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml
from genome_compare import compare, dump, onto, show
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00119")
RFE = os.path.join(REPO, "shared/data/references/release28/hiv/rfeval/hiv_elements")
PUB = os.path.join(HERE, "..", "published")
REC = "AF324493.2"
TREATED = {1: "GSM8656243_mutationMap_DMS_FSE_rep1.rc", 2: "GSM8656244_mutationMap_DMS_FSE_rep2.rc"}
UNTREATED = {1: "GSM8656245_mutationMap_DMS_ctrl_FSE_rep1.rc", 2: "GSM8656246_mutationMap_DMS_ctrl_FSE_rep2.rc"}
MIN_COV = 1000  # same depth cut-off as the pipeline


def read_rc(path):
    # one RNA Framework RC record: id, 4-bit packed sequence (high nibble first), uint32 mutation counts and coverage per position
    b = open(path, "rb").read()
    n = struct.unpack_from("<I", b, 0)[0]
    tid = b[4:4 + n].rstrip(b"\0").decode()
    o = 4 + n
    L = struct.unpack_from("<I", b, o)[0]
    o += 4
    packed = b[o:o + (L + 1) // 2]
    o += (L + 1) // 2
    seq = "".join("ACGTN"[(x >> 4) if i % 2 == 0 else (x & 15)] for i, x in ((i, packed[i // 2]) for i in range(L)))
    mut = np.array(struct.unpack_from(f"<{L}I", b, o))
    cov = np.array(struct.unpack_from(f"<{L}I", b, o + 4 * L))
    return tid, seq, mut, cov


xml = {r: read_xml(f"{RES}/norm/HIV-1_NL4-3_{r}/xml/{REC}.xml") for r in (1, 2)}
seq = xml[1][1]
pub, raw = {}, {}
for r in (1, 2):
    _, pseq, tm, tc = read_rc(f"{PUB}/{TREATED[r]}")
    _, _, um, uc = read_rc(f"{PUB}/{UNTREATED[r]}")
    ok = (tc >= MIN_COV) & (uc >= MIN_COV)
    rate = np.where(ok, tm / np.maximum(tc, 1) - um / np.maximum(uc, 1), np.nan)
    raw[r] = {"length": len(pseq), "treated_median_cov": float(np.median(tc)), "untreated_median_cov": float(np.median(uc))}
    pub[r], n, mism = onto(pseq, rate, seq)
start = seq.upper().replace("U", "T").find(pseq)
ac = np.array([b in "AC" for b in seq.upper()])
# restrict both profiles to the amplicon
amp = np.zeros(len(seq), bool)
amp[start:start + len(pseq)] = True
res = compare(seq, {r: np.where(amp, v[2], np.nan) for r, v in xml.items()}, pub, RFE, REC, mask=ac)
res.update({"amplicon_start": start + 1, "amplicon_length": len(pseq), "aligned": n, "mismatches": mism, "published_depth": raw})
dump(res, os.path.join(HERE, "..", "results.json"))
show("rnastruct00119 (FSE amplicon, A/C)", res)
print("amplicon", start + 1, start + len(pseq), raw)
