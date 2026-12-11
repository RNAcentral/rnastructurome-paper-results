#!/usr/bin/env python3
# Score pipeline, standalone RNA Framework and ShapeMapper 2 profiles on the same rf-eval structures; writes scores.tsv, pairs.tsv and replicates.tsv
import glob, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "shared", "lib"))
from common import auroc, coverage, paired_mask, read_db, read_xml, readable_bases, spearman
import pandas as pd
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

RES = os.path.join(HERE, "standalone")
PIPE = os.path.join(REPO, "shared/data/release28")
REFS = os.path.join(REPO, "shared/data/references")
# dataset: (organism, rf-eval set, DMS, records scored (None = all), molecules for replicate agreement)
DATASETS = {"rnastruct00140": ("escherichia_coli", "rrna_common", True, None, {"16S": "URS0000801AEA_511145", "23S": "URS0000763AE7_511145"}),
            "rnastruct00035": ("saccharomyces_cerevisiae", "small_rna", True, None, {"18S": "URS00005F2C2D_559292", "25S": "URS000061F377_559292"}),
            "rnastruct00025": ("sars_cov_2", "sars2_elements", False, {"MT510999.1"}, {"genome": "MT510999.1"})}
TOOLS = ("pipeline", "rnaframework", "shapemapper")
# the rules of rfeval_all, claim 2 and the jackknife: >= 70% of probe-readable bases measured in every replicate, one best-covered copy per Rfam family, no U snRNAs or 7SK
MIN_COV = 0.7
EXCLUDED_FAMILIES = {"U1_snRNA", "U2_snRNA", "U4_snRNA", "U5_snRNA", "U6_snRNA", "7SK_RNA"}
BEST_COPY = {}
for f in glob.glob(os.path.join(HERE, "..", "shared", "structures", "best_copy_rnastruct*.tsv")):
    BEST_COPY["rnastruct" + os.path.basename(f)[-9:-4]] = set(pd.read_csv(f, sep="\t").structure)


def family_ok(ds, sid):
    return sid.split("__")[-1] not in EXCLUDED_FAMILIES and (ds not in BEST_COPY or sid in BEST_COPY[ds])


def rep_cov(vs, s, e, seq, bases):
    # lowest coverage over replicates; a replicate with no profile counts as 0
    return min((coverage(v[s - 1:e], seq, bases) if v is not None and len(v) >= e else 0.0) for v in vs) if vs else 0.0


def load(tool, ds, label, rec):
    # one replicate's profile for one record, or None when the tool reports nothing for it
    if tool == "pipeline":
        f = f"{PIPE}/{ds}/norm/{label}/xml/{rec}.xml"
        return read_xml(f)[2] if os.path.exists(f) else None
    if tool == "rnaframework":
        f = f"{RES}/rnaframework/{ds}/{label}/{rec}.xml"
        return read_xml(f)[2] if os.path.exists(f) else None
    # ShapeMapper run with one copy of each scored sequence where that run exists (shapemapper_onecopy), else with the pipeline's reference
    sm = "shapemapper_onecopy" if os.path.isdir(f"{RES}/shapemapper_onecopy/{ds}") else "shapemapper"
    f = f"{RES}/{sm}/{ds}/{label}/{label}_{rec}_profile.txt"
    if not os.path.exists(f):
        return None
    lines = open(f).read().splitlines()
    head = lines[0].split("\t")
    # targets ShapeMapper does not normalise (too little depth) have no Norm_profile column
    if "Norm_profile" not in head:
        return np.full(len(lines) - 1, np.nan)
    col = head.index("Norm_profile")
    return np.array([float(l.split("\t")[col]) for l in lines[1:]])


def masked(v, seq, dms):
    return np.where([b in "AC" for b in seq[:len(v)]], v, np.nan) if dms else v


rows, reps, pairs = [], [], []
for ds, (org, rset, dms, keep, mols) in DATASETS.items():
    rf = f"{REFS}/release28/{org}/rfeval/{rset}"
    db = read_db(rf + ".db")
    labels = sorted(os.path.basename(os.path.dirname(d)) for d in glob.glob(f"{PIPE}/{ds}/norm/*_[0-9]*/xml"))
    groups = {}
    for lab in labels:
        groups.setdefault(re.sub(r"_\d+$", "", lab), []).append(lab)
    wins = [l.split()[:4] for l in open(rf + ".windows.tsv") if not l.startswith("#")]
    wins = [(rec, int(s), int(e), sid) for rec, s, e, sid in wins if keep is None or rec in keep]
    for group, labs in groups.items():
        cache = {(t, rec): [load(t, ds, lab, rec) for lab in labs] for t in TOOLS for rec in {w[0] for w in wins} | set(mols.values())}
        for rec, s, e, sid in wins:
            seq, dot = db[sid][0].upper(), db[sid][1]
            rcov = {t: rep_cov(cache[(t, rec)], s, e, seq, readable_bases(ds)) for t in TOOLS}
            fam = family_ok(ds, sid)
            prof = {}
            for t in TOOLS:
                vs = [v for v in cache[(t, rec)] if v is not None]
                if not vs:
                    prof[t] = np.full(e - s + 1, np.nan)
                    continue
                L = min(len(v) for v in vs)
                prof[t] = masked(np.nanmean(np.vstack([v[:L] for v in vs]), 0)[s - 1:e], seq, dms)
            n = min(len(p) for p in prof.values())
            common = np.all([~np.isnan(p[:n]) for p in prof.values()], 0)
            nscored = sum(b in "AC" for b in seq[:n]) if dms else n
            # AUROC of the pipeline and one other tool over the positions both report
            for o in ("rnaframework", "shapemapper"):
                both = ~np.isnan(prof["pipeline"][:n]) & ~np.isnan(prof[o][:n])
                unp = ~paired_mask(dot[:n])
                pairs.append((ds, group, sid, o, auroc(np.where(both, prof["pipeline"][:n], np.nan), dot[:n]),
                              auroc(np.where(both, prof[o][:n], np.nan), dot[:n]), int(both.sum()), rcov["pipeline"], rcov[o],
                              int(fam and rcov["pipeline"] >= MIN_COV and rcov[o] >= MIN_COV),
                              int((both & unp).sum()), int((both & ~unp).sum()), float(both.sum() / nscored) if nscored else 0.0, int(fam)))
            for t, p in prof.items():
                p = p[:n]
                cov = float((~np.isnan(p)).sum() / nscored) if nscored else 0.0
                rows.append((ds, group, sid, t, auroc(p, dot[:n]), auroc(np.where(common, p, np.nan), dot[:n]), cov, int(common.sum()), rcov[t], int(fam)))
        if len(labs) < 2:
            continue
        for mol, rec in mols.items():
            for t in TOOLS:
                vs = cache[(t, rec)][:2]
                if any(v is None for v in vs):
                    reps.append((ds, group, mol, t, np.nan, 0))
                    continue
                seq = read_xml(f"{PIPE}/{ds}/norm/{labs[0]}/xml/{rec}.xml")[1].upper()
                L = min(len(vs[0]), len(vs[1]), len(seq))
                r, k = spearman(masked(vs[0][:L], seq, dms), masked(vs[1][:L], seq, dms))
                reps.append((ds, group, mol, t, r, k))


def write(name, head, data):
    with open(os.path.join(HERE, name), "w") as fh:
        fh.write("\t".join(head) + "\n")
        for r in data:
            fh.write("\t".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n")
    print(f"{len(data)} rows -> {name}")


write("scores.tsv", ["dataset", "group", "structure", "tool", "auroc", "auroc_common", "coverage", "n_common", "cov_min_rep", "family_ok"], rows)
write("pairs.tsv", ["dataset", "group", "structure", "other", "auroc_pipeline", "auroc_other", "n_common", "cov_pipeline", "cov_other", "passes", "n_unpaired", "n_paired", "shared_frac", "family_ok"], pairs)
write("replicates.tsv", ["dataset", "group", "molecule", "tool", "spearman", "n"], reps)
