#!/usr/bin/env python3
# One rf-eval structure per Rfam family: the scored copy with the most measured (non-NaN) positions over its window, across all replicates and groups; usage: pick_best_copy.py rnastruct00040; writes best_copy_<id>.tsv here
import glob, json, os, sys
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "lib"))
from common import read_xml

DS = sys.argv[1]
RES = os.path.join(REPO, f"shared/data/release28/{DS}")
params = json.load(open(sorted(glob.glob(f"{RES}/pipeline_info/params_*.json"))[-1]))
from common import rfeval_set
RFE = os.path.join(REPO, "shared/data/references/release28/") + rfeval_set(DS).replace(".db", "")
windows = {l.split()[3]: (l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(f"{RFE}.windows.tsv") if not l.startswith("#")}
scored = set()
V2 = os.path.join(HERE, "rfeval", DS)
for f in glob.glob(f"{V2}/eval/*/*.metrics.tsv"):
    scored |= set(pd.read_csv(f, sep="\t").structure)
reps = sorted(d for d in glob.glob(f"{RES}/norm/*/xml") if os.path.basename(os.path.dirname(d)) in {os.path.basename(os.path.dirname(f)) for f in glob.glob(f"{V2}/eval/*/*.metrics.tsv")})
rows = []
for sid in sorted(scored):
    rec, s, e = windows[sid]
    meas = []
    for d in reps:
        x = f"{d}/{rec}.xml"
        meas.append(np.sum(~np.isnan(read_xml(x)[2][s - 1:e])) if os.path.exists(x) else 0)
    rows.append(dict(structure=sid, cls=sid.split("__")[-1], length=e - s + 1, measured_mean=np.mean(meas), measured_min=min(meas)))
d = pd.DataFrame(rows)
d["frac"] = d.measured_mean / d.length
best = d.sort_values(["cls", "measured_mean", "measured_min", "structure"], ascending=[True, False, False, True]).groupby("cls").head(1)
best.to_csv(os.path.join(HERE, f"best_copy_{DS}.tsv"), sep="\t", index=False)
print(f"{len(d)} scored structures in {d.cls.nunique()} families; kept {len(best)}")
print(best.round(2).to_string(index=False))
