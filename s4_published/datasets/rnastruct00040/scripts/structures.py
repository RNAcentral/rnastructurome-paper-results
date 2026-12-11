#!/usr/bin/env python3
# Score every rf-eval structure of rnastruct00040 against the published profile (AUROC ours vs published) and count NaNs in our RDAT
import collections, glob, gzip, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml, read_db, auroc, spearman
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00040")
RFE = os.path.join(REPO, "shared/data/references/release28/homo_sapiens/rfeval")
PUB = os.path.join(HERE, "..", "published")
GROUPS = {"in_vivo": "invivo", "in_vitro": "invitro"}

db = read_db(f"{RFE}/small_rna.db")
windows = {l.split()[3]: (l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(f"{RFE}/small_rna.windows.tsv") if not l.startswith("#")}


def read_published(path):
    tx = collections.OrderedDict()
    for line in gzip.open(path, "rt"):
        t, _, base, val = line.rstrip("\n").split("\t")
        s, v = tx.setdefault(t, ([], []))
        s.append(base.upper().replace("T", "U")); v.append(np.nan if val == "NULL" else float(val))
    return {t: ("".join(s), np.array(v)) for t, (s, v) in tx.items()}


def read_rdat(path):
    for line in open(path):
        if line.startswith("REACTIVITY\t"):
            return np.array([np.nan if x == "NaN" else float(x) for x in line.split("\t", 1)[1].split()])


def published_on(seq, pub):
    # published values on the structure's sequence: exact or containing match, unique hits only
    hits = [(n, s.find(seq)) for n, (s, _) in pub.items() if seq in s]
    if len(hits) != 1:
        return None, None
    n, off = hits[0]
    return n, pub[n][1][off:off + len(seq)]


out = []
for group, tag in GROUPS.items():
    pub = read_published(os.path.join(PUB, f"GSE146952_sRNA_icSHAPE-MaP_{tag}_shape.txt.gz"))
    reps = {}
    for d in sorted(glob.glob(f"{RES}/norm/HEK293T_sRNA_{group}_*/xml")):
        reps[d.split("/")[-2]] = {os.path.basename(x)[:-4]: x for x in glob.glob(f"{d}/*.xml")}
    for sid, (rec, s, e) in windows.items():
        seq, dot = db[sid]
        prof = [read_xml(r[rec])[2][s - 1:e] for r in reps.values() if rec in r]
        rdat = f"{RES}/fold/HEK293T_sRNA_{group}/rdat/{rec}.rdat"
        if len(prof) != 2 or not os.path.exists(rdat):
            continue
        name, pm = published_on(seq, pub)
        if pm is None:
            continue
        om = np.nanmean(np.vstack(prof), 0)
        out.append({"group": group, "structure": sid, "cls": sid.split("__")[1], "published": name, "length": len(seq),
                    "rdat_nan": int(np.isnan(read_rdat(rdat)[s - 1:e]).sum()),
                    "ours_values": int((~np.isnan(om)).sum()), "pub_values": int((~np.isnan(pm)).sum()),
                    "both_values": int((~np.isnan(om) & ~np.isnan(pm)).sum()),
                    "auroc_ours": auroc(om, dot), "auroc_pub": auroc(pm, dot), "spearman": spearman(om, pm)[0]})

json.dump(out, open(os.path.join(HERE, "..", "structures.json"), "w"), indent=1, default=float)
c = collections.Counter((r["group"], r["cls"]) for r in out)
z = collections.Counter((r["group"], r["cls"]) for r in out if r["rdat_nan"] == 0)
for k in sorted(c):
    print(*k, c[k], "no NaN:", z[k])
