#!/usr/bin/env python3
# Rebuilds release-28 rf-eval results against the pruned rf-eval sets (rnacentral-probing-reference 4d9ce16) by keeping only the metrics rows of structures still in each run's set, rows are independent (per-structure rotation baselines), so this equals rerunning rf-eval
import glob, json, os, sys
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import pandas as pd

ROOT = REPO
RES = f"{ROOT}/shared/data/release28"
REFS = f"{ROOT}/shared/data/references/release28"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "lib"))
from common import rfeval_set

summary = []
for dsdir in sorted(glob.glob(f"{RES}/*/")):
    ds = os.path.basename(dsdir.rstrip("/"))
    metrics = sorted(glob.glob(f"{dsdir}eval/*/*.metrics.tsv"))
    params = sorted(glob.glob(f"{dsdir}pipeline_info/params_*.json"))
    if not metrics or not params:
        continue
    rel = rfeval_set(ds)
    if not rel:
        continue
    db = f"{REFS}/{rel}"
    keep = {l[1:].split()[0] for l in open(db) if l.startswith(">")}
    before, after, dropped = set(), set(), set()
    for f in metrics:
        lines = open(f).readlines()
        sids = {l.split("\t")[0] for l in lines[1:] if l.strip()}
        out = os.path.join(HERE, "rfeval", ds, "eval", os.path.basename(os.path.dirname(f)), os.path.basename(f))
        os.makedirs(os.path.dirname(out), exist_ok=True)
        # rows copied verbatim, so kept values are byte-identical to the original run
        open(out, "w").writelines(lines[:1] + [l for l in lines[1:] if l.split("\t")[0] in keep])
        before |= sids; after |= sids & keep; dropped |= sids - keep
    summary.append(dict(dataset=ds, rfeval_set=rel, structures_before=len(before), structures_after=len(after),
                        dropped=",".join(sorted(dropped))))
s = pd.DataFrame(summary)
s.to_csv(os.path.join(HERE, "rfeval_changes.tsv"), sep="\t", index=False)
ch = s[s.structures_before != s.structures_after]
print(f"{len(s)} datasets with rf-eval; {len(ch)} lose structures")
print(ch[["dataset", "rfeval_set", "structures_before", "structures_after"]].to_string(index=False))
