"""REMBRANDT: find where the RNA labels go wrong. Compares the authors' RNA table with GEO's series matrix (one column per GSM). No survival is read."""
import gzip
import json

import numpy as np

import integration_rembrandt_build as B

D = B.D
P = {"201983_s_at": "EGFR", "224588_at": "XIST", "201909_at": "RPS4Y1", "207039_at": "CDKN2A", "209644_x_at": "CDKN2A", "211156_at": "CDKN2A", "204956_at": "MTAP", "211363_s_at": "MTAP"}


def read(path, start=None):
    head, out = {}, {}
    with gzip.open(path, "rt", encoding="utf8", errors="replace") as f:
        if start is None:
            head["cols"] = f.readline().rstrip("\r\n").split("\t")
        for line in f:
            k = line[:60].split("\t")[0].strip('"')
            if start and (k in ("!Sample_title", "!Sample_geo_accession", "!Sample_data_processing") or k == "ID_REF"):
                head.setdefault(k, [q.strip('"') for q in line.rstrip("\r\n").split("\t")[1:]])
            if k in P:
                out[k] = np.array([float(q) if q not in ("", "null") else np.nan for q in line.rstrip("\r\n").split("\t")[1:]])
    return head, out


if __name__ == "__main__":
    h1, a = read(D / "GSE108474_REMBRANDT_GeneExpression.txt.gz")
    h2, b = read(D / "GSE108474_series_matrix.txt.gz", True)
    print("table", len(h1["cols"]), h1["cols"][:3], "| matrix", len(h2["ID_REF"]), h2["!Sample_title"][:3], h2["!Sample_data_processing"][0][:150])
    print("inside table XIST-RPS4Y1", np.corrcoef(a["224588_at"], a["201909_at"])[0, 1].round(2), "inside matrix", np.corrcoef(b["224588_at"], b["201909_at"])[0, 1].round(2))
    json.dump({"title": h2["!Sample_title"], "gsm": h2["!Sample_geo_accession"], **{k: v.tolist() for k, v in b.items()}}, open(D / "rna_matrix.json", "w"))
    clin = json.loads((D / "clin.json").read_text())
    g = np.array([clin.get(t, {}).get("GENDER", "?").upper()[:1] or "?" for t in h2["!Sample_title"]])
    auc = lambda x, y: float(np.mean([(y < v).mean() + .5 * (y == v).mean() for v in x]))
    for k in ("224588_at", "201909_at"):
        print("matrix,", P[k], "male against female AUC", round(auc(b[k][g == "M"], b[k][g == "F"]), 3), (g == "M").sum(), (g == "F").sum())
