"""Track A position: ceiling analysis (EXPLORATORY). Training cache only (output/trackA_position/cache.npz).
1) oracle: within-patient 5-fold CV (optimistic ceiling; can exploit batch/sample structure)
2) cross-cohort: LOCO with L1-logistic (locked-protocol clone), HistGradientBoosting on top-50 PCs, HGB on HVGs
3) Neftel-residual: genes residualised on 4 Neftel state scores within patient, then same LOCO
4) per-patient comparison with Neftel MES-(NPC+OPC) axis and a supervised 4-score logistic.
Does NOT touch gse273274 or patel2024_synapse.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
CACHE = ROOT / "output" / "trackA_position" / "cache.npz"
OUTD = ROOT / "output" / "trackA_ceiling"
SEED, FIT_CAP, NPC = 20261211, 300, 50
C_GRID = [0.001, 0.003, 0.01, 0.03, 0.1]


def load():
    z = np.load(CACHE, allow_pickle=True)
    genes = list(z["genes"]); pats = {}
    for k in z.files:
        if k.startswith("Z|"):
            _, c, p = k.split("|")
            pats[(c, p)] = (z[k].astype(np.float32), z[f"y|{c}|{p}"].astype(int))
    return genes, pats


def neftel_states(genes):
    import csv
    gi = {g: i for i, g in enumerate(genes)}
    mm = {}
    for r in csv.DictReader(open(ROOT / "data" / "external" / "position_sigs" / "neftel_metamodules.csv")):
        mm.setdefault(r["geneset"], []).append(r["genesymbol"])
    st = {"MES": mm["MES1"] + mm["MES2"], "AC": mm["AC"], "NPC": mm["NPC1MM"] + mm["NPC2MM"], "OPC": mm["OPC"]}
    return {k: np.array([gi[g] for g in v if g in gi]) for k, v in st.items()}, mm, gi


def scores4(Z, st):
    return np.stack([Z[:, st[k]].mean(1) for k in ("MES", "AC", "NPC", "OPC")], 1)


def residualise(Z, S):
    D = np.c_[np.ones(len(S)), S]
    beta, *_ = np.linalg.lstsq(D, Z, rcond=None)
    return (Z - D @ beta).astype(np.float32)


def sample(pats, keys, rng, fx):
    Xs, ys, ws = [], [], []
    for k in keys:
        Z, y = fx[k], pats[k][1]
        for v in (1, 0):
            idx = rng.permutation(np.where(y == v)[0])[:FIT_CAP]
            Xs.append(Z[idx]); ys.append(np.full(len(idx), v)); ws.append(np.full(len(idx), 0.5 / len(idx)))
    return np.vstack(Xs), np.concatenate(ys), np.concatenate(ws)


def auc(y, s):
    return float(roc_auc_score(y, s))


def loco_logit(pats, fx, rng):
    """L1 logistic, inner LOCO for C, as locked protocol."""
    cohorts = sorted({c for c, _ in pats}); out = {}
    for held in cohorts:
        tr = [k for k in pats if k[0] != held]; te = [k for k in pats if k[0] == held]
        Zt = np.vstack([fx[k] for k in tr]); sd = Zt.std(0); gsel = np.where(sd > 1e-3)[0]
        inner = {}
        for C in C_GRID:
            sc = []
            for ih in sorted({k[0] for k in tr}):
                itr = [k for k in tr if k[0] != ih]; ite = [k for k in tr if k[0] == ih]
                X, y, w = sample(pats, itr, rng, fx)
                m = LogisticRegression(penalty="l1", C=C, solver="liblinear", max_iter=2000).fit(X[:, gsel], y, sample_weight=w * len(y))
                sc.append(0.5 if not np.any(m.coef_) else np.mean([auc(pats[k][1], m.decision_function(fx[k][:, gsel])) for k in ite]))
            inner[C] = float(np.mean(sc))
        bc = max(C_GRID, key=lambda c: (inner[c], -c))
        X, y, w = sample(pats, tr, rng, fx)
        m = LogisticRegression(penalty="l1", C=bc, solver="liblinear", max_iter=2000).fit(X[:, gsel], y, sample_weight=w * len(y))
        for k in te:
            out[f"{k[0]}|{k[1]}"] = auc(pats[k][1], m.decision_function(fx[k][:, gsel]))
    return out


def loco_hgb(pats, fx, rng, mode):
    cohorts = sorted({c for c, _ in pats}); out = {}
    for held in cohorts:
        tr = [k for k in pats if k[0] != held]; te = [k for k in pats if k[0] == held]
        X, y, w = sample(pats, tr, rng, fx)
        if mode == "pc":
            pca = PCA(NPC, random_state=0).fit(X)
            tf = pca.transform
        else:  # top 2000 HVG (variance across pooled training sample, label-free)
            sel = np.argsort(X.var(0))[::-1][:2000]
            tf = lambda A, sel=sel: A[:, sel]
        m = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, max_depth=4, l2_regularization=1.0, random_state=0)
        m.fit(tf(X), y, sample_weight=w * len(y))
        for k in te:
            out[f"{k[0]}|{k[1]}"] = auc(pats[k][1], m.predict_proba(tf(fx[k]))[:, 1])
    return out


def oracle(pats, fx, rng):
    res = {}
    for k in pats:
        Z, y = fx[k], pats[k][1]
        nmin = int(min(y.sum(), (1 - y).sum())); nf = min(5, nmin)
        skf = StratifiedKFold(nf, shuffle=True, random_state=0)
        o_h, o_l = np.zeros(len(y)), np.zeros(len(y))
        P = PCA(NPC, random_state=0).fit_transform(Z)  # unsupervised, whole patient
        for a, b in skf.split(P, y):
            w = np.where(y[a] == 1, 0.5 / y[a].sum(), 0.5 / (1 - y[a]).sum()) * len(a)
            h = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.05, max_depth=3, l2_regularization=1.0, random_state=0).fit(P[a], y[a], sample_weight=w)
            o_h[b] = h.predict_proba(P[b])[:, 1]
            l = LogisticRegression(C=0.05, max_iter=2000).fit(P[a][:, :20], y[a], sample_weight=w)
            o_l[b] = l.decision_function(P[b][:, :20])
        res[f"{k[0]}|{k[1]}"] = {"hgb_pc50": auc(y, o_h), "logit_pc20": auc(y, o_l)}
    return res


def main():
    genes, pats = load(); rng = np.random.default_rng(SEED)
    st, mm, gi = neftel_states(genes)
    import trackA_position_sigs as S
    bench = S.load_benchmarks()
    u = bench["neftel_MES_minus_NPC_OPC"]
    idx = np.array([gi[g] for g, _ in u if g in gi]); wv = np.array([w for g, w in u if g in gi], dtype=np.float32)
    keys = [f"{c}|{p}" for c, p in pats]
    neftel = {f"{c}|{p}": auc(pats[(c, p)][1], pats[(c, p)][0][:, idx] @ wv / len(wv)) for c, p in pats}
    # per-patient state scores and residualised genes
    Sc = {k: scores4(pats[k][0], st) for k in pats}
    fx_raw = {k: pats[k][0] for k in pats}
    fx_res = {k: residualise(pats[k][0], Sc[k]) for k in pats}
    # supervised 4-score logistic LOCO (4 scores z-scored within patient)
    n4 = {}
    for held in sorted({c for c, _ in pats}):
        tr = [k for k in pats if k[0] != held]
        X = np.vstack([(Sc[k] - Sc[k].mean(0)) / (Sc[k].std(0) + 1e-6) for k in tr]); y = np.concatenate([pats[k][1] for k in tr])
        m = LogisticRegression(C=1.0, max_iter=1000).fit(X, y)
        for k in [k for k in pats if k[0] == held]:
            s = Sc[k]; n4[f"{k[0]}|{k[1]}"] = auc(pats[k][1], m.decision_function((s - s.mean(0)) / (s.std(0) + 1e-6)))
    print("oracle", flush=True)
    orc = oracle(pats, fx_raw, rng)
    orc_res = oracle(pats, fx_res, rng)
    print("loco", flush=True)
    R = {"loco_logit_L1": loco_logit(pats, fx_raw, rng),
         "loco_hgb_pc50": loco_hgb(pats, fx_raw, rng, "pc"),
         "loco_hgb_hvg2000": loco_hgb(pats, fx_raw, rng, "hvg"),
         "resid_loco_logit_L1": loco_logit(pats, fx_res, rng),
         "resid_loco_hgb_pc50": loco_hgb(pats, fx_res, rng, "pc")}
    # neftel axis AUC after residualisation is ~0.5 by construction (sanity)
    sanity = {f"{c}|{p}": auc(pats[(c, p)][1], fx_res[(c, p)][:, idx] @ wv / len(wv)) for c, p in pats}
    mean = lambda d: float(np.mean(list(d.values())))
    table = {"neftel_MES_minus_NPC_OPC": mean(neftel), "neftel_4score_logit_LOCO": mean(n4),
             "oracle_hgb_pc50": float(np.mean([v["hgb_pc50"] for v in orc.values()])),
             "oracle_logit_pc20": float(np.mean([v["logit_pc20"] for v in orc.values()])),
             "oracle_resid_hgb_pc50": float(np.mean([v["hgb_pc50"] for v in orc_res.values()])),
             "oracle_resid_logit_pc20": float(np.mean([v["logit_pc20"] for v in orc_res.values()])),
             **{n: mean(d) for n, d in R.items()}, "sanity_neftel_axis_on_residual_genes": mean(sanity)}
    vs = {}
    nv = np.array([neftel[k] for k in keys])
    for n, d in R.items():
        v = np.array([d[k] for k in keys])
        vs[n] = {"n_gt_neftel": int((v > nv).sum()), "mean_diff": float((v - nv).mean()),
                 "wilcoxon_p_two_sided": float(wilcoxon(v, nv).pvalue)}
    res = {"label": "EXPLORATORY ceiling analysis, training cache only", "n_patients": len(keys),
           "neftel_genes_used": {k: int(len(v)) for k, v in st.items()},
           "mean_auc": table, "vs_neftel": vs, "per_patient": {
               k: {"n_in": int(pats[tuple(k.split('|'))][1].sum()), "n_out": int((1 - pats[tuple(k.split('|'))][1]).sum()),
                   "neftel": neftel[k], "neftel_4score_logit": n4[k], "oracle": orc[k], "oracle_resid": orc_res[k],
                   **{n: d[k] for n, d in R.items()}} for k in keys}}
    OUTD.mkdir(parents=True, exist_ok=True)
    (OUTD / "result.json").write_text(json.dumps(res, indent=2))
    print(json.dumps({"mean_auc": table, "vs_neftel": vs}, indent=2))


if __name__ == "__main__":
    main()
