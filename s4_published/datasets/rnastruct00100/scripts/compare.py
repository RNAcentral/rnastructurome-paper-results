#!/usr/bin/env python3
# rnastruct00100: compare our rf-norm rRNA profiles with the published DMS mutation rates (GSE254264 CoSTseq rib_* rRNA counts on the 35S pre-rRNA RDN37-1)
import gzip, os, pickle, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml, spearman
from genome_compare import compare, dump
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00100")
RFE = os.path.join(REPO, "shared/data/references/release28/saccharomyces_cerevisiae/rfeval/small_rna")
PUB = os.path.join(HERE, "..", "published")
MOLS = {"18S": "URS00005F2C2D_559292", "5.8S": "URS00001BF64E_559292", "25S": "URS000061F377_559292"}
FILES = {"WT": ["GSM8037005_rib_wild_1", "GSM8037006_rib_wild_2", "GSM8037007_rib_wild_3"],
         "dbp7KO": ["GSM8037008_rib_dbp7_1", "GSM8037009_rib_dbp7_2", "GSM8037010_rib_dbp7_3"]}
MIN_COV = 1000  # same depth cut-off as the pipeline


try:
    from numpy._core.multiarray import _reconstruct
except ImportError:
    from numpy.core.multiarray import _reconstruct


class NumpyOnly(pickle.Unpickler):
    # the GEO pickles reference only these three numpy names (checked with pickletools); refuse anything else
    def find_class(self, module, name):
        if (module, name) == ("numpy.core.multiarray", "_reconstruct"):
            return _reconstruct
        if (module, name) in {("numpy", "dtype"), ("numpy", "ndarray")}:
            return getattr(np, name)
        raise pickle.UnpicklingError(f"refused {module}.{name}")

r37 = "".join(l.strip() for l in open(f"{PUB}/RDN37-1.fa") if not l.startswith(">"))
out = {}
for group, files in FILES.items():
    rates = []
    for f in files:
        mut, cov = NumpyOnly(gzip.open(f"{PUB}/{f}_counts_rrna.pkl.gz")).load()
        r = np.where(cov >= MIN_COV, mut / np.maximum(cov, 1), np.nan)
        # arrays run in chrXII (plus-strand) order and one position off: transcript position j is array index 6856 - j (offset scan: rho 0.94 vs 0.08 unreversed)
        rates.append(np.append(r[::-1][1:], np.nan))
    out[group] = {}
    for mol, rec in MOLS.items():
        o = {r: read_xml(f"{RES}/norm/BY4741_{group}_{r}/xml/{rec}.xml") for r in (1, 2, 3)}
        seq = o[1][1].upper().replace("U", "T")
        start = r37.find(seq)
        ac = np.array([b in "AC" for b in seq])
        p = {r: v[start:start + len(seq)] for r, v in zip((1, 2, 3), rates)}
        res = compare(seq, {r: v[2] for r, v in o.items()}, p, RFE, rec, mask=ac)
        res.update({"record": rec, "start_in_RDN37": start})
        out[group][mol] = res
        print(f"{group:7} {mol:4} rho {res['spearman'][0]:.3f} (n {res['spearman'][1]}) pearson {res['pearson_w95']:.3f} per-rep {[round(x, 3) for x in res['per_replicate'].values()]} "
              f"reps ours {[round(x, 3) for x in res['rep_ours']]} pub {[round(x, 3) for x in res['rep_pub']]} pos ours {res['ours_mean_positions']} pub {res['pub_mean_positions']} AC {int(ac.sum())} "
              f"windows median {res['windows_100nt']['median']:.3f} min {res['windows_100nt']['min']:.3f}")
        for el in res["elements"]:
            print(f"        {el['structure']:<36} ours {el['auroc_ours']:.3f} pub {el['auroc_pub']:.3f} rho {el['spearman']:.3f} n {el['n_ours']}/{el['n_pub']}")
dump(out, os.path.join(HERE, "..", "results.json"))
