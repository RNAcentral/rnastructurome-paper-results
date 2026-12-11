# Shared readers and statistics for comparing pipeline reactivities with published profiles
import gzip, math, re
import numpy as np
from scipy import stats
import os
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))


def read_xml(path):
    text = open(path).read()
    tid = re.search(r'<transcript id="([^"]+)"', text).group(1)
    seq = re.sub(r"\s", "", re.search(r"<sequence>(.*?)</sequence>", text, re.S).group(1))
    vals = re.sub(r"\s", "", re.search(r"<reactivity>(.*?)</reactivity>", text, re.S).group(1)).split(",")
    return tid, seq, np.array([np.nan if v == "NaN" else float(v) for v in vals])


def read_wig(path, length):
    vals, opener = np.full(length, np.nan), gzip.open if path.endswith(".gz") else open
    for line in opener(path, "rt"):
        if line[0].isdigit():
            pos, v = line.split()
            if int(pos) <= length:
                vals[int(pos) - 1] = float(v)
    return vals


def read_db(path):
    out, lines = {}, [l.strip() for l in open(path) if l.strip()]
    for i in range(0, len(lines), 3):
        out[lines[i][1:]] = (lines[i + 1], lines[i + 2])
    return out


def paired_mask(dot):
    return np.array([c not in ".-_,:" for c in dot])


def both(a, b):
    m = ~np.isnan(a) & ~np.isnan(b)
    return a[m], b[m]


def spearman(a, b, min_n=20):
    x, y = both(a, b)
    return (stats.spearmanr(x, y)[0], len(x)) if len(x) >= min_n else (np.nan, len(x))


def pearson_winsor(a, b, min_n=20, q=95):
    x, y = both(a, b)
    if len(x) < min_n:
        return np.nan
    return stats.pearsonr(np.minimum(x, np.percentile(x, q)), np.minimum(y, np.percentile(y, q)))[0]


def auroc(profile, dot):
    # high reactivity should mean unpaired; returns nan without both classes
    m = ~np.isnan(profile)
    unp, r = ~paired_mask(dot)[m], profile[m]
    if unp.sum() < 3 or (~unp).sum() < 3:
        return np.nan
    return stats.mannwhitneyu(r[unp], r[~unp]).statistic / (unp.sum() * (~unp).sum())


def window_spearman(a, b, win=50, step=25, min_n=20):
    rs = []
    for s in range(0, len(a) - win + 1, step):
        r, _ = spearman(a[s:s + win], b[s:s + win], min_n)
        if not math.isnan(r):
            rs.append(r)
    return np.array(rs)


def read_xlsx(path):
    # minimal stdlib xlsx reader: {sheet name: list of rows (lists of str/float/None)}
    import zipfile, xml.etree.ElementTree as ET
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
          "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
    z = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", ns):
            shared.append("".join(t.text or "" for t in si.iter(f"{{{ns['m']}}}t")))
    rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    out = {}
    for sh in ET.fromstring(z.read("xl/workbook.xml")).find("m:sheets", ns):
        target = rels[sh.get(f"{{{ns['r']}}}id")].lstrip("/")
        target = target if target.startswith("xl/") else "xl/" + target
        rows = []
        for row in ET.fromstring(z.read(target)).iter(f"{{{ns['m']}}}row"):
            cells = {}
            for c in row.findall("m:c", ns):
                col = "".join(ch for ch in c.get("r") if ch.isalpha())
                idx = 0
                for ch in col:
                    idx = idx * 26 + ord(ch) - 64
                v = c.find("m:v", ns)
                if v is None:
                    val = None
                elif c.get("t") == "s":
                    val = shared[int(v.text)]
                elif c.get("t") in ("str", "inlineStr", "b"):
                    val = v.text
                else:
                    try:
                        val = float(v.text)
                    except ValueError:
                        val = v.text
                cells[idx - 1] = val
            rows.append([cells.get(i) for i in range(max(cells) + 1)] if cells else [])
        out[sh.get("name")] = rows
    return out


_READABLE = None


def readable_bases(ds):
    # bases a dataset's own profiles report (structures/readable_bases.tsv: AC for DMS without four-base mode, AGU for 00040, else ACGU)
    global _READABLE
    if _READABLE is None:
        import os
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "structures", "readable_bases.tsv")
        _READABLE = {l.split("\t")[0]: l.split("\t")[1].strip() for l in open(path) if not l.startswith("\t")}
    return set(_READABLE.get(ds if str(ds).startswith("rnastruct") else f"rnastruct{ds}") or "ACGU")


def coverage(profile, seq, bases):
    # share of a window's readable positions (base in bases) that carry a value
    m = np.array([b in bases for b in seq.upper().replace("T", "U")])
    return float(np.isfinite(profile[m]).mean()) if m.any() else float("nan")


def rfeval_set(ds):
    # the dataset's rf-eval set (path under release28/), as its pipeline run used it
    import glob, json, os
    res = os.path.join(REPO, "shared/data/release28")
    ref = json.load(open(sorted(glob.glob(f"{res}/{ds}/pipeline_info/params_*.json"))[-1])).get("rfeval_reference")
    return ref.split("release28/")[1] if ref else None


_REPCOV_WIN = {}


def replicate_coverage(ds, group, sid, res=None, label_of=None):
    # lowest share of a structure's probe-readable bases measured in any one replicate of a condition group (NaN when the structure or group is missing)
    import glob, os, re
    ds = ds if str(ds).startswith("rnastruct") else f"rnastruct{ds}"
    res = res or os.path.join(REPO, "shared/data/release28")
    if ds not in _REPCOV_WIN:
        rel = rfeval_set(ds)
        base = os.path.join(REPO, f"shared/data/references/release28/{rel[:-3]}")
        w = {l.split()[3]: (l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(base + ".windows.tsv") if l.strip() and not l.startswith(("#", "ref_seq_id"))}
        _REPCOV_WIN[ds] = (w, read_db(base + ".db"))
    w, db = _REPCOV_WIN[ds]
    if sid not in w or sid not in db:
        return float("nan")
    ref, s, e = w[sid]
    cs = [coverage(read_xml(x)[2][s - 1:e], db[sid][0], readable_bases(ds))
          for x in glob.glob(f"{res}/{ds}/norm/{group}_*/xml/{ref}.xml") if re.fullmatch(re.escape(group) + r"_\d+", x.split("/")[-3])]
    return min(cs) if cs else float("nan")
