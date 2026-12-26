"""REMBRANDT patients for the patient-choice test. No survival value is read here. Run directly to print the quality check.
Loss (fixed before the RNA link was looked at): HMM copy state 0 at the array probe nearest to the middle of CDKN2A (chr9 21.970 Mb); the Xba array decides (its probe lies in the gene), Hind only if there is no Xba.
RNA: probe 207039_at (CDKN2A), with the wrong gene names of the GEO table repaired (src/integration_rembrandt_fixnames.py). Label odds: logistic model of loss on standardized RNA in the 504 TCGA source patients, RNA only, because IDH is not measured here and diagnosis is unknown for some."""
import gzip
import json
from collections import Counter

import integration_rna_choice_real as Z
import numpy as np

H = Z.H
D = H.ROOT / "data" / "external" / "integration_rembrandt"
MID = 21_970_000


def table():
    cn, rna, clin, geo = (json.loads((D / f).read_text()) for f in ("cn.json", "rna_fixed.json", "clin.json", "geo_samples.json"))
    who = {x["gsm"]: x["patient id"] for x in geo["S"]}
    call = {}
    for f, v in sorted(cn.items()):
        r = min(v["cdkn2a"], key=lambda q: abs(q[0] - MID))
        call.setdefault(who[f.split("_")[0]], {}).setdefault("Xba" if "xba" in f.lower() else "Hind", (r[3], r[1], v["noise"], v["share_state2"]))
    with gzip.open(D / "GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz", "rt") as f:
        m = {q[1].lstrip("X"): q[0] for q in (l.split() for l in f.read().splitlines()[1:]) if len(q) == 2}
    rn = {}
    for k, c in enumerate(rna["columns"]):
        if c.lstrip("X") in m:
            rn.setdefault(m[c.lstrip("X")], {p: float(rna[p][k]) for p in rna if p != "columns"})
    ids = sorted(p for p in call if p in rn and p in clin and clin[p]["has_os"] and clin[p]["DISEASE_TYPE"] != "NON_TUMOR")
    return ids, call, rn, clin


def patients():
    """ids, label odds from RNA, true loss, covariates for survival: age, age missing, glioblastoma, diagnosis unknown"""
    ids, call, rn, clin = table()
    us, ys, _, _ = H.load()
    st = lambda q: (q - q.mean()) / q.std()
    B = H.logit(st(us)[:, None], ys * 1.)
    u = np.array([rn[p]["207039_at"] for p in ids])
    y = np.array([(call[p].get("Xba") or call[p]["Hind"])[0] == 0 for p in ids])
    a = np.array([np.mean([float(q) for q in clin[p]["AGE_RANGE"].split("-")]) if "-" in clin[p]["AGE_RANGE"] else np.nan for p in ids])
    age = np.where(np.isnan(a), 0, (a - np.nanmean(a)) / np.nanstd(a))
    dx = [clin[p]["DISEASE_TYPE"] for p in ids]
    z = np.column_stack([age, np.isnan(a), [q == "GBM" for q in dx], [q not in ("GBM", "ASTROCYTOMA", "OLIGODENDROGLIOMA", "MIXED") for q in dx]]).astype(float)
    return ids, np.clip(B[0] + B[1] * st(u), -7, 7), y, z


if __name__ == "__main__":
    ids, call, rn, clin = table()
    print("patients with RNA, DNA and a filled survival field:", len(ids), "| arrays", Counter(tuple(sorted(call[p])) for p in ids))
    both = [p for p in ids if len(call[p]) == 2]
    print("Xba state x Hind state:", sorted(Counter((call[p]["Xba"][0], call[p]["Hind"][0]) for p in both).items()))
    print("same loss call on both arrays:", round(np.mean([(call[p]["Xba"][0] == 0) == (call[p]["Hind"][0] == 0) for p in both]), 3), "of", len(both))
    for s in range(5):
        v = [call[p]["Xba"][1] for p in ids if "Xba" in call[p] and call[p]["Xba"][0] == s]
        if v:
            print("  Xba state", s, "n", len(v), "log2 ratio quartiles", np.percentile(v, [25, 50, 75]).round(2).tolist())
    print("RNA spread by probe (SD):", {p: round(float(np.std([rn[i][p] for i in ids])), 2) for p in rn[ids[0]]})
    _, l0, y, z = patients()
    print("losses", int(y.sum()), "by diagnosis", {d: [int(sum(y[i] for i, p in enumerate(ids) if clin[p]["DISEASE_TYPE"] == d)), sum(clin[p]["DISEASE_TYPE"] == d for p in ids)] for d in sorted({clin[p]["DISEASE_TYPE"] for p in ids})})
    print("age known", int((1 - z[:, 1]).sum()), "GBM", int(z[:, 2].sum()), "diagnosis unknown", int(z[:, 3].sum()))
