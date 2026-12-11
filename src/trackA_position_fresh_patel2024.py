"""Track A position model: fresh locked test on Patel/Tessema 2024 (Synapse syn51858131).
Prereg: paper/trackA_position_fresh_patel2024_prereg_LOCKED_2026-12-11.md. One run; refuses to overwrite.
Same final-model code path as trackA_position_fresh_gse273274.py.
"""
from __future__ import annotations
import csv, hashlib, json, sys
from pathlib import Path
import numpy as np
import scipy.io, scipy.sparse as sp
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import trackA_position_data as PD
import trackA_position_loco as L
import trackA_position_sigs as S
from trackA_position_fresh_gse273274 import zscore

D = ROOT / "data" / "external" / "patel2024_synapse" / "export"
OUT = ROOT / "output" / "trackA_position" / "fresh_patel2024.json"
PRIMARY = ["Gr4-GBM-1", "Gr4-GBM-2", "Gr4-GBM-3"]
EXPLORATORY = ["Gr4-AST", "Gr3-ODG"]


def final_model():
    genes, pats = L.load()
    rng = np.random.default_rng(L.SEED)
    keys = list(pats)
    Zt = np.vstack([pats[k][0] for k in keys])
    gsel = np.where((Zt > Zt.min(0) + 1e-3).mean(0) >= L.DET)[0]
    inner = {}
    for C in L.C_GRID:
        sc = []
        for ih in sorted({k[0] for k in keys}):
            itr = [k for k in keys if k[0] != ih]; ite = [k for k in keys if k[0] == ih]
            X, y, w = L.training_matrix(pats, itr, rng)
            m = L.fit(X[:, gsel], y, w, C)
            sc.append(L.mean_auc(m, pats, ite, gsel) if np.any(m.coef_) else 0.5)
        inner[C] = float(np.mean(sc))
    bestC = max(L.C_GRID, key=lambda c: (inner[c], -c))
    X, y, w = L.training_matrix(pats, keys, rng)
    return genes, gsel, L.fit(X[:, gsel], y, w, bestC), bestC, inner


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    genes, gsel, model, bestC, inner = final_model()
    gi = {g: i for i, g in enumerate(genes)}
    neftel = S.load_benchmarks()["neftel_MES_minus_NPC_OPC"]
    u = [(gi[g], wt) for g, wt in neftel if g in gi]
    idx = np.array([i for i, _ in u]); wv = np.array([wt for _, wt in u], np.float32)

    names = (D / "genes.txt").read_text().splitlines()
    X = sp.csc_matrix(scipy.io.mmread(str(D / "counts.mtx")))
    with open(D / "cells.csv", newline="") as fh:
        cells = list(csv.DictReader(fh))
    pat = np.array([c["patient"] for c in cells]); reg = np.array([c["region"] for c in cells])
    names, X = PD.dedup(names, X)
    lib = np.asarray(X.sum(0)).ravel()

    res = {"C": bestC, "inner_auc": inner, "patients": {}}
    for pid in PRIMARY + EXPLORATORY:
        sel = np.where((pat == pid) & (lib >= 500))[0]
        Xp = X[:, sel]; yp = (reg[sel] == "CE").astype(int)
        n1, n0 = int(yp.sum()), int((1 - yp).sum())
        rec = {"role": "primary" if pid in PRIMARY else "exploratory",
               "n_CE": n1, "n_NE": n0, "n_before_umi_filter": int((pat == pid).sum())}
        if n1 >= PD.MIN_SIDE and n0 >= PD.MIN_SIDE:
            Z, nfound = zscore(names, Xp, genes)
            rec.update(eligible=True, genes_found=nfound,
                       model_auc=float(roc_auc_score(yp, model.decision_function(Z[:, gsel]))),
                       neftel_auc=float(roc_auc_score(yp, Z[:, idx] @ wv / len(wv))))
        else:
            rec["eligible"] = False
        res["patients"][pid] = rec
        print(pid, rec, flush=True)
    el = [r for p, r in res["patients"].items() if p in PRIMARY and r.get("eligible")]
    res["n_eligible_primary"] = len(el)
    if el:
        res["model_mean_auc"] = float(np.mean([r["model_auc"] for r in el]))
        res["neftel_mean_auc"] = float(np.mean([r["neftel_auc"] for r in el]))
        res["n_model_gt_neftel"] = int(sum(r["model_auc"] > r["neftel_auc"] for r in el))
        res["n_model_gt_0.5"] = int(sum(r["model_auc"] > 0.5 for r in el))
    res["verdict_replicates"] = bool(len(el) >= 2 and res["n_model_gt_0.5"] == len(el))
    res["verdict_beats_neftel"] = bool(len(el) >= 2 and res["n_model_gt_neftel"] == len(el))
    res["code_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "patients"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
