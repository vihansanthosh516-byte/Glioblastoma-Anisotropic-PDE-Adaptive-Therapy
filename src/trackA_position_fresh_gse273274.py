"""Track A position model: fresh locked test on GSE273274 (never used before).
Prereg: paper/trackA_position_fresh_gse273274_prereg_LOCKED_2026-12-10.md. One run; refuses to overwrite.
Final model = same recipe as trackA_position_loco.py, trained on ALL 16 cached patients (C by inner leave-one-cohort-out).
"""
from __future__ import annotations
import gzip, hashlib, json, sys
from pathlib import Path
import numpy as np
import scipy.io, scipy.sparse as sp
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import trackA_position_data as PD
import trackA_position_loco as L
import trackA_position_sigs as S

D = ROOT / "data" / "external" / "gse273274"
OUT = ROOT / "output" / "trackA_position" / "fresh_gse273274.json"
PAT = {"R1": ("GSM8425587_R1.GC", "GSM8425586_R1.GS"), "R2": ("GSM8425589_R2.GC", "GSM8425588_R2.GS"),
       "R3": ("GSM8425591_R3.GC", "GSM8425590_R3.GS")}


def load_patient(core, surr, chm):
    mats, names = [], None
    for pre in (core, surr):
        with gzip.open(D / f"{pre}.features.tsv.gz", "rt") as fh:
            feats = [l.rstrip("\n").split("\t") for l in fh]
        with gzip.open(D / f"{pre}.matrix.mtx.gz", "rb") as fh:
            X = sp.csr_matrix(scipy.io.mmread(fh))
        ge = np.array([len(f) < 3 or f[2] == "Gene Expression" for f in feats])
        names = names or [f[1] for f, k in zip(feats, ge) if k]
        mats.append(sp.csc_matrix(X[ge]))
    y = np.r_[np.ones(mats[0].shape[1], int), np.zeros(mats[1].shape[1], int)]
    X = sp.hstack(mats).tocsc()
    names, X = PD.dedup(names, X)
    ok = np.asarray(X.sum(0)).ravel() >= 500
    X, y = X[:, ok], y[ok]
    mal = PD.cnv_malignant(X, names, chm)
    return names, X[:, mal], y[mal]


def zscore(names, X, genes):
    gi = {g: i for i, g in enumerate(names)}
    lib = np.asarray(X.sum(0)).ravel().astype(np.float32)
    M = np.zeros((X.shape[1], len(genes)), np.float32)
    have = [j for j, g in enumerate(genes) if g in gi]
    Lg = np.log2(X[[gi[genes[j]] for j in have]].toarray().astype(np.float32) / lib[None, :] * 1e4 + 1).T
    sd = Lg.std(0); sd[sd == 0] = 1
    M[:, have] = (Lg - Lg.mean(0)) / sd
    return M, len(have)


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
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
    model = L.fit(X[:, gsel], y, w, bestC)
    neftel = S.load_benchmarks()["neftel_MES_minus_NPC_OPC"]
    gi = {g: i for i, g in enumerate(genes)}
    chm = PD.chrom_map()
    res = {"C": bestC, "inner_auc": inner, "patients": {}}
    for pid, (core, surr) in PAT.items():
        names, Xp, yp = load_patient(core, surr, chm)
        n1, n0 = int(yp.sum()), int((1 - yp).sum())
        rec = {"n_core_malignant": n1, "n_surround_malignant": n0}
        if n1 >= PD.MIN_SIDE and n0 >= PD.MIN_SIDE:
            Z, nfound = zscore(names, Xp, genes)
            u = [(gi[g], wt) for g, wt in neftel if g in gi]
            idx = np.array([i for i, _ in u]); wv = np.array([wt for _, wt in u], np.float32)
            rec.update(eligible=True, genes_found=nfound,
                       model_auc=float(roc_auc_score(yp, model.decision_function(Z[:, gsel]))),
                       neftel_auc=float(roc_auc_score(yp, Z[:, idx] @ wv / len(wv))))
        else:
            rec["eligible"] = False
        res["patients"][pid] = rec
        print(pid, rec, flush=True)
    el = [r for r in res["patients"].values() if r.get("eligible")]
    res["n_eligible"] = len(el)
    if el:
        res["model_mean_auc"] = float(np.mean([r["model_auc"] for r in el]))
        res["neftel_mean_auc"] = float(np.mean([r["neftel_auc"] for r in el]))
        res["n_model_gt_neftel"] = int(sum(r["model_auc"] > r["neftel_auc"] for r in el))
        res["n_model_gt_0.5"] = int(sum(r["model_auc"] > 0.5 for r in el))
    res["verdict_replicates"] = bool(el and len(el) >= 2 and res["n_model_gt_0.5"] == len(el))
    res["verdict_beats_neftel"] = bool(el and len(el) >= 2 and res["n_model_gt_neftel"] == len(el))
    res["code_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "patients"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
