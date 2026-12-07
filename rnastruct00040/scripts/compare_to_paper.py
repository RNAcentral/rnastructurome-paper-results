#!/usr/bin/env python3
# Compare rnastruct00040 rf-norm reactivities with the published icSHAPE-MaP reactivities (GSE146952), matched by sequence
import collections, glob, gzip, json, math, os, re, sys

RESULTS, REF_FA, PUB_DIR, OUT = sys.argv[1:5]
GROUPS = {"in_vivo": "invivo", "in_vitro": "invitro"}


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line.upper().replace("U", "T"))
    return {k: "".join(v) for k, v in seqs.items()}


def read_published(path):
    tx = collections.OrderedDict()
    for line in gzip.open(path, "rt"):
        t, _, base, val = line.rstrip("\n").split("\t")
        seq, vals = tx.setdefault(t, ([], []))
        seq.append(base.upper().replace("U", "T")); vals.append(None if val == "NULL" else float(val))
    return {t: ("".join(s), v) for t, (s, v) in tx.items()}


def read_xml(path):
    text = open(path).read()
    tid = re.search(r'<transcript id="([^"]+)"', text).group(1)
    seq = re.sub(r"\s", "", re.search(r"<sequence>(.*?)</sequence>", text, re.S).group(1))
    vals = [None if v.strip() == "NaN" else float(v) for v in re.sub(r"\s", "", re.search(r"<reactivity>(.*?)</reactivity>", text, re.S).group(1)).split(",")]
    return tid, seq, vals


def rank(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i]); r = [0.0] * len(xs); i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2
        i = j + 1
    return r


def pearson(x, y):
    n = len(x); mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y)); sx = math.sqrt(sum((a - mx) ** 2 for a in x)); sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sxy / (sx * sy) if sx and sy else float("nan")


def spearman(x, y):
    return pearson(rank(x), rank(y))


def paired(a, b):
    return [(x, y) for x, y in zip(a, b) if x is not None and y is not None and not math.isnan(x) and not math.isnan(y)]


def median(xs):
    # constant profiles (some miRNAs) give nan correlations; leave them out
    xs = sorted(x for x in xs if not math.isnan(x)); n = len(xs)
    return float("nan") if not n else (xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2)


def match(pub_seq, ref):
    # exact, then published inside ours, then ours inside published; returns (record, offset of published pos 0 in ours)
    hits = [(r, 0) for r, s in ref.items() if s == pub_seq]
    if not hits:
        hits = [(r, s.find(pub_seq)) for r, s in ref.items() if pub_seq in s]
    if not hits:
        hits = [(r, -pub_seq.find(s)) for r, s in ref.items() if len(s) >= 0.8 * len(pub_seq) and s in pub_seq]
    return hits


ref = read_fasta(REF_FA)
summary, rows = {}, []
for group, pub_tag in GROUPS.items():
    pub = read_published(os.path.join(PUB_DIR, f"GSE146952_sRNA_icSHAPE-MaP_{pub_tag}_shape.txt.gz"))
    reps = {}
    for d in sorted(glob.glob(os.path.join(RESULTS, "norm", f"HEK293T_sRNA_{group}_*", "xml"))):
        rep = d.split("_")[-1].split("/")[0]
        reps[rep] = {}
        for x in glob.glob(os.path.join(d, "*.xml")):
            tid, seq, vals = read_xml(x)
            reps[rep][tid.split(".")[0] if tid.count(".") and not tid.endswith("_9606") else tid] = (seq, vals)
    counts = collections.Counter()
    for name, (pseq, pvals) in pub.items():
        cls = name.split("_")[0]
        n_pub = sum(v is not None for v in pvals)
        hits = match(pseq, ref)
        counts["published"] += 1
        if not hits:
            rows.append(dict(group=group, published=name, cls=cls, record="", status="no sequence match", n_pub=n_pub)); continue
        counts["matched"] += 1
        record, off = hits[0]
        ours = {}
        for rep, data in reps.items():
            if record in data:
                rseq, rvals = data[record]
                ours[rep] = [rvals[i + off] if 0 <= i + off < len(rvals) else None for i in range(len(pseq))]
        if not ours:
            rows.append(dict(group=group, published=name, cls=cls, record=record, status="no profile in our run", n_pub=n_pub)); continue
        counts["profiled"] += 1
        mean = [None if any(o[i] is None for o in ours.values()) else sum(o[i] for o in ours.values()) / len(ours) for i in range(len(pseq))]
        pr = paired(pvals, mean)
        row = dict(group=group, published=name, cls=cls, record=record, status="compared", n_pub=n_pub, n_both=len(pr),
                   n_reps=len(ours), multi_match=len(hits))
        if len(pr) >= 20:
            row["spearman"] = spearman(*zip(*pr)); row["pearson"] = pearson(*zip(*pr))
        if len(ours) == 2:
            rr = paired(*ours.values())
            if len(rr) >= 20:
                row["rep_spearman"] = spearman(*zip(*rr))
        rows.append(row)
    comp = [r for r in rows if r["group"] == group and "spearman" in r]
    by_cls = {}
    for c in sorted({r["cls"] for r in comp}):
        cr = [r for r in comp if r["cls"] == c]
        by_cls[c] = dict(n=len(cr), median_spearman=median([r["spearman"] for r in cr]), median_pearson=median([r["pearson"] for r in cr]),
                         median_rep_spearman=median([r["rep_spearman"] for r in cr if "rep_spearman" in r]))
    summary[group] = dict(counts=dict(counts), compared=len(comp), median_spearman=median([r["spearman"] for r in comp]),
                          median_pearson=median([r["pearson"] for r in comp]),
                          median_rep_spearman=median([r["rep_spearman"] for r in comp if "rep_spearman" in r]), by_class=by_cls)

os.makedirs(OUT, exist_ok=True)
json.dump(summary, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
keys = ["group", "published", "cls", "record", "status", "n_pub", "n_both", "n_reps", "multi_match", "spearman", "pearson", "rep_spearman"]
with open(os.path.join(OUT, "per_transcript.tsv"), "w") as fh:
    fh.write("\t".join(keys) + "\n")
    for r in rows:
        fh.write("\t".join("" if r.get(k) is None else (f"{r[k]:.3f}" if isinstance(r.get(k), float) else str(r[k])) for k in keys) + "\n")
print(json.dumps(summary, indent=1))
