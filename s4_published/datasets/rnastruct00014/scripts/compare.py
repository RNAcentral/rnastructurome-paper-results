#!/usr/bin/env python3
# rnastruct00014: compare our rf-norm profiles on the 8 PR8 segments with the published DMS mutation frequencies (GSE122286, in vivo and in vitro vmRNA)
import gzip, os, sys
import numpy as np
from Bio import Align
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "shared", "lib"))
from common import read_xml, spearman
from genome_compare import compare, dump, onto
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))

RES = os.path.join(REPO, "shared/data/release28/rnastruct00014")
RFE = os.path.join(REPO, "shared/data/references/release28/influenza_a_virus/rfeval/iav_elements")
PUB = os.path.join(HERE, "..", "published")
RECS = ["NC_002016.1", "NC_002017.1", "NC_002018.1", "NC_002019.1", "NC_002020.1", "NC_002021.1", "NC_002022.1", "NC_002023.1"]
WIGS = {"in_vivo": ("GSM3463235_Invivo_rep1", "GSM3463236_Invivo_rep2"), "in_vitro": ("GSM3463237_Invitro_rep1", "GSM3463238_Invitro_rep2")}


def read_fasta(path):
    out, name = {}, None
    for line in gzip.open(path, "rt"):
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = ""
        else:
            out[name] += line.strip().upper()
    return out


def read_wig(path):
    out, c = {}, None
    for line in gzip.open(path, "rt"):
        if line.startswith("variableStep"):
            c = line.split("chrom=")[1].strip()
        elif line[0].isdigit():
            p, v = line.split()
            out.setdefault(c, {})[int(p)] = float(v)
    return out


pseqs = read_fasta(f"{PUB}/GSM3463244_Invivo_reference.fasta.gz")
ours_seq = {rec: read_xml(f"{RES}/norm/Influenza_A_PR8_in_vivo_1/xml/{rec}.xml")[1].upper().replace("U", "T") for rec in RECS}
# pair each published segment with the record it aligns best to
al = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-1, mismatch_score=-1)
pairing = {seg: max(RECS, key=lambda r: al.score(s.replace("U", "T"), ours_seq[r])) for seg, s in pseqs.items()}
out = {"pairing": pairing}
for cond, files in WIGS.items():
    wig = {r: read_wig(f"{PUB}/{f}.wig.gz") for r, f in zip((1, 2), files)}
    out[cond] = {}
    pooled_o, pooled_p = [], []
    for seg, rec in pairing.items():
        seq = ours_seq[rec]
        ac = np.array([b in "AC" for b in seq])
        o = {r: read_xml(f"{RES}/norm/Influenza_A_PR8_{cond}_{r}/xml/{rec}.xml")[2] for r in (1, 2)}
        p = {}
        for r in (1, 2):
            pv = np.full(len(pseqs[seg]), np.nan)
            for pos, v in wig[r].get(seg, {}).items():
                pv[pos - 1] = v
            p[r], n, mism = onto(pseqs[seg], pv, seq)
        res = compare(seq, o, p, RFE, rec, mask=ac)
        res.update({"record": rec, "published_length": len(pseqs[seg]), "aligned": n, "mismatches": mism})
        out[cond][seg] = res
        pooled_o.append(np.where(ac, np.nanmean(np.vstack([o[1], o[2]]), 0), np.nan))
        pooled_p.append(np.where(ac, np.nanmean(np.vstack([p[1], p[2]]), 0), np.nan))
        print(f"{cond:8} {seg:9} {rec} len {len(seq)}/{len(pseqs[seg])} mism {mism} off {res['offset_check_best']} rho {res['spearman'][0]:.3f} (n {res['spearman'][1]}) "
              f"reps ours {res['rep_ours'][0]:.3f} pub {res['rep_pub'][0]:.3f} pos ours {res['ours_mean_positions']} pub {res['pub_mean_positions']} AC {int(ac.sum())}")
        for el in res["elements"]:
            print(f"     {el['structure']:<30} ours {el['auroc_ours']:.3f} pub {el['auroc_pub']:.3f} rho {el['spearman']:.3f} n {el['n_ours']}/{el['n_pub']}")
    out[cond]["all_segments"] = {"spearman": spearman(np.concatenate(pooled_o), np.concatenate(pooled_p))}
    print(cond, "all segments", out[cond]["all_segments"])
dump(out, os.path.join(HERE, "..", "results.json"))
