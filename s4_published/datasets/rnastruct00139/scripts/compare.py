#!/usr/bin/env python3
# rnastruct00139: compare our E. coli rRNA profiles (4U-DMS-MaP, mature and nascent) with the published raw DMS mutation rates (GSE157014)
import gzip, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml, spearman
from genome_compare import compare, dump, onto, show
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00139")
RFE = os.path.join(REPO, "shared/data/references/release28/escherichia_coli/rfeval/rrna_common")
PUB = os.path.join(HERE, "..", "published")
MOLS = {"16S": ("URS0000801AEA_511145", "E.c.16S_rRNA"), "23S": ("URS0000763AE7_511145", "E.c.23S__rRNA")}
# our group -> published column per replicate
GROUPS = {"Escherichia_coli_MRE600": {1: "DMS_ctrl"},
          "Escherichia_coli_MRE600_4sU_10min": {1: "4sU_10m_DMS_1", 2: "4sU_10m_DMS_2"},
          "Escherichia_coli_MRE600_Rif_30s": {1: "Rif_30s_DMS"}, "Escherichia_coli_MRE600_Rif_1min": {1: "Rif_1m_DMS"},
          "Escherichia_coli_MRE600_Rif_1.5min": {1: "Rif_1.5m_DMS", 2: "Rif_1.5m_DMS2"}, "Escherichia_coli_MRE600_Rif_2.5min": {1: "Rif_2.5m_DMS"}}

rows = [l.rstrip("\n").split("\t") for l in gzip.open(os.path.join(PUB, "GSE157014_mutation_rates_all_datasets.tsv.gz"), "rt")]
head, rows = rows[0], rows[1:]
tab = {}
for r in rows:
    tab.setdefault(r[0], []).append(r)

res = {}
for g, cols in GROUPS.items():
    res[g] = {}
    for mol, (rec, pname) in MOLS.items():
        reps = sorted(cols)
        ours = {r: read_xml(f"{RES}/norm/{g}_{r}/xml/{rec}.xml")[2] for r in reps}
        seq = read_xml(f"{RES}/norm/{g}_{reps[0]}/xml/{rec}.xml")[1]
        ac = np.array([b in "AC" for b in seq.upper()])
        pseq = "".join(r[2] for r in tab[pname])
        pub = {}
        for r, c in cols.items():
            pv = np.array([float(x[head.index(c)]) if x[head.index(c)] not in ("", "NA", "nan") else np.nan for x in tab[pname]])
            pub[r], n, mism = onto(pseq, pv, seq)
        rr = compare(seq, ours, pub, RFE, rec, mask=ac)
        rr["replicate_matrix"] = {f"{o}-{p}": spearman(np.where(ac, ours[o], np.nan), np.where(ac, pub[p], np.nan))[0] for o in ours for p in pub}
        rr.update({"record": rec, "published_length": len(pseq), "aligned": n, "mismatches": mism, "columns": cols})
        res[g][mol] = rr
        show(f"00139 {g} {mol}", rr)
dump(res, os.path.join(HERE, "..", "results.json"))
