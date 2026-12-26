"""REMBRANDT RNA table on GEO (GSE108474): gene names are attached to the wrong rows, both in the authors' table and in the series matrix. Found 2026-12-25.
Rule found from sex genes only: the values are in chip-set order (62 control probes, old U133A probes, U133B probes, then the newer 155xxxx to 157xxxx probes),
while the names were sorted as text and the control probes were dropped from the names only.
WARNING: checked against raw files (src/integration_rembrandt_rawcheck.py): right for the U133A and U133B probes, NOT right for the 155xxxx to 157xxxx probes. Do not use those.
This rebuilds the order, tests it on genes NOT used to find it (own DNA copy number, same-gene probe pairs), and writes rna_fixed.json. No survival is read."""
import gzip
import json
import re
import tarfile

import numpy as np

import integration_rembrandt_build as B

D = B.D
auc = lambda hi, lo: float(np.mean([(lo < v).mean() + .5 * (lo == v).mean() for v in hi]))
WANT = {"207039_at": "CDKN2A", "209644_x_at": "CDKN2A", "211156_at": "CDKN2A", "204956_at": "MTAP", "211363_s_at": "MTAP", "201983_s_at": "EGFR", "201984_s_at": "EGFR",
        "204053_x_at": "PTEN", "211711_s_at": "PTEN", "202246_s_at": "CDK4", "203131_at": "PDGFRA", "224588_at": "XIST", "201909_at": "RPS4Y1"}
CN = {"EGFR": (7, 54_900_000, 55_400_000), "PTEN": (10, 89_300_000, 89_900_000), "CDK4": (12, 56_200_000, 56_700_000), "PDGFRA": (4, 54_600_000, 55_000_000), "MTAP": (9, 21_700_000, 22_000_000)}


def order(names):
    new = lambda k: re.match(r"15[5-7]\d{4}_", k) is not None
    b = lambda k: not new(k) and re.match(r"2\d{5}_", k) is not None and int(k[:6]) >= 222385
    full = [f"AFFX_{q}" for q in range(62)] + [k for k in names if not new(k) and not b(k)] + [k for k in names if b(k)] + [k for k in names if new(k)]
    return full[:len(names)]  # the 62 control probes were dropped from the names but not from the values, so the last 62 rows of the chip are cut off


if __name__ == "__main__":
    z = np.load(D / "rna_table.npz", allow_pickle=True)
    V, names = z["V"], [str(k) for k in z["ids"]]
    O = order(names)
    j = {k: i for i, k in enumerate(O)}
    old = {k: i for i, k in enumerate(names)}
    print("names", len(names), "moved block", sum(k[:2] == "15" and len(k.split("_")[0]) == 7 for k in names), "| shift of 201909_at", old["201909_at"] - j["201909_at"], "and 224588_at", old["224588_at"] - j["224588_at"], "(sex rows say 9859 and 9387)")
    with gzip.open(D / "GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz", "rt") as f:
        m = {q[1].lstrip("X"): q[0] for q in (l.split() for l in f.read().splitlines()[1:]) if len(q) == 2}
    pid = [m.get(str(c).lstrip("X")) for c in z["cols"]]
    clin, geo = json.loads((D / "clin.json").read_text()), json.loads((D / "geo_samples.json").read_text())
    g = np.array([clin.get(p, {}).get("GENDER", "?").upper()[:1] for p in pid])
    for k in ("224588_at", "201909_at"):
        print(WANT[k], "male against female AUC", round(auc(V[j[k]][g == "M"], V[j[k]][g == "F"]), 3))
    who, cn = {x["gsm"]: x["patient id"] for x in geo["S"]}, {}
    with tarfile.open(D / "GSE108475_RAW.tar", "r|") as t:
        for x in t:
            if "cnchp" in x.name.lower() and "_B_" not in x.name:
                a = B.rows(gzip.decompress(t.extractfile(x).read()))
                for s, (c, lo, hi) in CN.items():
                    q = a["l2r"][(a["chr"] == c) & (a["pos"] > lo) & (a["pos"] < hi)]
                    if len(q):
                        cn.setdefault(s, {}).setdefault(who[x.name.split("_")[0]], []).append(float(np.median(q)))
    for k, s in WANT.items():
        if s in CN:
            i = [q for q, p in enumerate(pid) if p in cn[s]]
            c = np.array([np.mean(cn[s][pid[q]]) for q in i])
            print(f"{s:<7}{k:<13} RNA against own copy number, correlation: names as published {np.corrcoef(V[old[k]][i], c)[0, 1]:+.2f}, names fixed {np.corrcoef(V[j[k]][i], c)[0, 1]:+.2f}  (n {len(i)})")
    print("same-gene probe pairs, fixed: EGFR", np.corrcoef(V[j["201983_s_at"]], V[j["201984_s_at"]])[0, 1].round(2), "PTEN", np.corrcoef(V[j["204053_x_at"]], V[j["211711_s_at"]])[0, 1].round(2))
    json.dump({"columns": [str(c) for c in z["cols"]], **{k: V[j[k]].tolist() for k in ("207039_at", "209644_x_at", "211156_at")}}, open(D / "rna_fixed.json", "w"))
