#!/usr/bin/env python3
# Per-dataset mFMI of whole-transcript refolds at each chemistry's default and at the new (DMS, NAI) or pooled-best (2A3) setting, references with AUROC >= 0.7; writes fixed_per_dataset.tsv
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
JK = os.path.dirname(HERE)
# chemistry: (default, setting compared with it)
SETTINGS = {"DMS": ((4.6, -2.0), (3.0, -0.6)), "NAI": ((2.2, -0.8), (2.2, -0.6)), "2A3": ((1.0, -0.4), (0.4, 0.0))}

sc = pd.read_csv(os.path.join(HERE, "scores.tsv"), sep="\t")
sc["s"], sc["i"] = sc.slope.round(3), sc.intercept.round(3).replace(-0.0, 0.0)
sc = sc.drop_duplicates(["dataset", "group", "structure", "s", "i"]).set_index(["dataset", "group", "structure", "s", "i"]).mfmi_strict
ds = pd.read_csv(os.path.join(JK, "..", "shared", "datasets.tsv"), sep="\t").set_index("dataset")
tasks = pd.read_csv(os.path.join(JK, "tasks_all.tsv"), sep="\t")
tasks = tasks[tasks.dataset.isin(ds.index[ds.in_paper == "yes"]) & (tasks.coverage_readable.fillna(0) >= 0.7) & (tasks.auroc >= 0.7)]

out = []
for chem, ((s0, i0), (s, i)) in SETTINGS.items():
    rows = []
    for r in tasks[tasks.dataset.map(ds.chemical) == chem].itertuples():
        k0, k1 = (r.dataset, r.group, r.structure, s0, i0), (r.dataset, r.group, r.structure, s, i)
        if k0 in sc.index and k1 in sc.index:
            rows.append((r.dataset, sc[k0], sc[k1]))
    x = pd.DataFrame(rows, columns=["dataset", "default", "new"]).groupby("dataset").agg(default=("default", "mean"), new=("new", "mean"), n=("new", "size")).reset_index()
    out.append(x.assign(chem=chem, slope=s, intercept=i))
res = pd.concat(out)
res["delta"] = res.new - res["default"]
res.to_csv(os.path.join(HERE, "fixed_per_dataset.tsv"), sep="\t", index=False)
