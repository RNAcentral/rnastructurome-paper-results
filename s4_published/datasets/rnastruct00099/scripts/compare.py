#!/usr/bin/env python3
# rnastruct00099: compare our E. coli rRNA profiles (msDMS-MaP, in cell and cell-free) with the published ShapeMapper 2 Norm_profile (GSE285333)
import glob, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml, spearman
from genome_compare import compare, dump, onto, read_shapemapper, show
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00099")
RFE = os.path.join(REPO, "shared/data/references/release28/escherichia_coli/rfeval/rrna_common")
PUB = os.path.join(HERE, "..", "published")
MOLS = {"16S": "URS0000801AEA_511145", "23S": "URS0000763AE7_511145"}
# our group -> published extracted folder per replicate and molecule (main profile only; .txtga is the N7-G track)
GROUPS = {"Escherichia_coli_K12": {1: "GSM9612344_REP1_{m}sInCell_processed", 2: "GSM9612345_REP2_{m}sInCell_processed"},
          "Escherichia_coli_K12_invitro": {1: "GSM8700904_{m}s_cell_free_ecoli_rRNA_rep1_processed", 2: "GSM8700906_{m}s_cellfree_ecoli_rRNA_rep2_processed"}}

res = {}
for g, folders in GROUPS.items():
    res[g] = {}
    for mol, rec in MOLS.items():
        ours = {r: read_xml(f"{RES}/norm/{g}_{r}/xml/{rec}.xml")[2] for r in (1, 2)}
        seq = read_xml(f"{RES}/norm/{g}_1/xml/{rec}.xml")[1]
        ac = np.array([b in "AC" for b in seq.upper()])
        pub, aln = {}, {}
        for r, fd in folders.items():
            f = glob.glob(os.path.join(PUB, fd.format(m=mol[:2].lower()), "*_profile.txt"))[0]
            pseq, pv = read_shapemapper(f, "Norm_profile")
            pub[r], n, mism = onto(pseq, pv, seq)
            aln[r] = (len(pseq), n, mism)
        r = compare(seq, ours, pub, RFE, rec, mask=ac)
        r["replicate_matrix"] = {f"{o}-{p}": spearman(np.where(ac, ours[o], np.nan), np.where(ac, pub[p], np.nan))[0] for o in ours for p in pub}
        r.update({"record": rec, "alignment": aln})
        res[g][mol] = r
        show(f"00099 {g} {mol}", r)
        print("   published", aln, "matrix", {k: round(v, 3) for k, v in r["replicate_matrix"].items()})
dump(res, os.path.join(HERE, "..", "results.json"))
