"""REMBRANDT: are RNA and DNA matched to the right patients, and is the loss call sound? No survival is read.
EGFR copy number against EGFR RNA; sex genes against recorded gender; MTAP (next to CDKN2A) against the loss call; each CDKN2A probe."""
import gzip
import tarfile

import integration_rembrandt_build as B
import integration_rembrandt_data as P
import numpy as np

PROBES = {"201983_s_at": "EGFR", "224588_at": "XIST", "201909_at": "RPS4Y1", "204956_at": "MTAP", "211363_s_at": "MTAP", "207039_at": "CDKN2A", "209644_x_at": "CDKN2A", "211156_at": "CDKN2A"}
auc = lambda hi, lo: float(np.mean([(lo < v).mean() + .5 * (lo == v).mean() for v in hi])) if len(hi) and len(lo) else np.nan
ids, call, rn, clin = P.table()
with gzip.open(P.D / "GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz", "rt") as f:
    m = {q[1].lstrip("X"): q[0] for q in (l.split() for l in f.read().splitlines()[1:]) if len(q) == 2}
E = {}
with gzip.open(P.D / "GSE108474_REMBRANDT_GeneExpression.txt.gz", "rt") as f:
    pid = [m.get(c.lstrip("X")) for c in f.readline().rstrip("\r\n").split("\t")]
    for line in f:
        k = line[:30].split("\t")[0].strip('"')
        if k in PROBES:
            E[k] = dict(zip(pid, map(float, line.rstrip("\r\n").split("\t")[1:])))
geo = P.json.loads((P.D / "geo_samples.json").read_text())
who, eg = {x["gsm"]: x["patient id"] for x in geo["S"]}, {}
with tarfile.open(P.D / "GSE108475_RAW.tar", "r|") as t:
    for x in t:
        if "cnchp" in x.name.lower() and "_B_" not in x.name:
            a = B.rows(gzip.decompress(t.extractfile(x).read()))
            q = a[(a["chr"] == 7) & (a["pos"] > 54_900_000) & (a["pos"] < 55_400_000)]
            eg.setdefault(who[x.name.split("_")[0]], []).append(float(np.median(q["l2r"])) if len(q) else np.nan)
e = np.array([np.nanmax(eg[p]) for p in ids])
r = np.array([E["201983_s_at"][p] for p in ids])
print("EGFR amplified (log2 ratio above 1):", int((e > 1).sum()), "AUC of EGFR RNA", round(auc(r[e > 1], r[e <= 1]), 3), "correlation", round(float(np.corrcoef(e, r)[0, 1]), 3))
g = np.array([clin[p]["GENDER"].upper()[:1] for p in ids])
for k in ("224588_at", "201909_at"):
    if k in E:
        v = np.array([E[k][p] for p in ids])
        print(PROBES[k], "male against female AUC", round(auc(v[g == "M"], v[g == "F"]), 3), "n", int((g == "M").sum()), int((g == "F").sum()))
y = np.array([(call[p].get("Xba") or call[p]["Hind"])[0] == 0 for p in ids])
l = np.array([(call[p].get("Xba") or call[p]["Hind"])[1] for p in ids])
gbm = np.array([clin[p]["DISEASE_TYPE"] == "GBM" for p in ids])
for k in E:
    if PROBES[k] in ("MTAP", "CDKN2A"):
        v = np.array([E[k][p] for p in ids])
        print(PROBES[k], k, "loss AUC all", round(auc(v[~y], v[y]), 3), "GBM", round(auc(v[~y & gbm], v[y & gbm]), 3), "correlation with copy number", round(float(np.corrcoef(v, l)[0, 1]), 3))
