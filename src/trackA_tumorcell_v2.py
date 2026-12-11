"""Track A tumor-cell position model v2: three new ideas under the SAME LOCO protocol as trackA_position_loco.py.
Development data only (the 5 training cohorts in cache.npz). Spent test sets (gse273274, patel2024) are NOT touched.
Hyperparameters are chosen only by inner leave-one-cohort-out on the training cohorts of each outer fold.
Ideas:
  A  neftel_residual : score = z(Neftel axis) + lam * z(L1-logistic on genes residualised against the Neftel axis); lam in {0..2} (lam=0 = Neftel)
  C  state_nonlinear : nonlinear model (poly-2 logistic / small gradient boosting) on the 6 Neftel meta-module scores
  D  nmf_programs    : NMF gene programs (pos/neg parts of within-patient z) learned on training cells, ridge logistic on activations
Baselines: Neftel MES-(NPC+OPC) and the prior L1 model (per-patient AUROC read from output/trackA_position/result.json).
"""
from __future__ import annotations
import hashlib, json, sys, time, csv
from pathlib import Path
import numpy as np
from scipy.stats import wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.decomposition import NMF
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.preprocessing import PolynomialFeatures, StandardScaler
from sklearn.pipeline import make_pipeline

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
CACHE = ROOT / "output" / "trackA_position" / "cache.npz"
PRIOR = ROOT / "output" / "trackA_position" / "result.json"
OUTD = ROOT / "output" / "trackA_tumorcell_v2"
OUT = OUTD / "result.json"
SEED, CAP, DET = 20261211, 300, 0.05
CAP_NMF = 150
MODS = ["MES1", "MES2", "AC", "NPC1MM", "NPC2MM", "OPC"]
SGN = {"MES1": 1, "MES2": 1, "AC": 1, "NPC1MM": -1, "NPC2MM": -1, "OPC": -1}
C_A = [0.003, 0.01, 0.03]
LAM_A = [0.0, 0.25, 0.5, 1.0, 2.0]
C_D, K_D, NG_D = [0.01, 0.1, 1.0], [8, 16, 32], 2000


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def load():
    z = np.load(CACHE, allow_pickle=True)
    genes = list(z["genes"]); pats = {}
    for k in z.files:
        if k.startswith("Z|"):
            _, c, p = k.split("|")
            pats[(c, p)] = (z[k].astype(np.float32), z[f"y|{c}|{p}"].astype(int))
    return genes, pats


def sample(keys, pats, rng, cap):
    """balanced per-patient sample, returns list of (key, idx, y, w)"""
    out = []
    for k in keys:
        y = pats[k][1]
        for v in (1, 0):
            idx = rng.permutation(np.where(y == v)[0])[:cap]
            out.append((k, idx, np.full(len(idx), v), np.full(len(idx), 0.5 / len(idx))))
    return out


def gather(smp, arr):
    return np.vstack([arr[k][i] for k, i, _, _ in smp])


def lab(smp):
    return np.concatenate([y for _, _, y, _ in smp]), np.concatenate([w for _, _, _, w in smp])


def pauc(score_fn, pats, keys):
    return [roc_auc_score(pats[k][1], score_fn(k)) for k in keys]


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    OUTD.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    genes, pats = load()
    gi = {g: i for i, g in enumerate(genes)}
    cohorts = sorted({c for c, _ in pats})
    rng = np.random.default_rng(SEED)
    mm = {}
    for r in csv.DictReader(open(ROOT / "data" / "external" / "position_sigs" / "neftel_metamodules.csv")):
        mm.setdefault(r["geneset"], []).append(r["genesymbol"])
    midx = {m: np.array([gi[g] for g in mm[m] if g in gi]) for m in MODS}
    # Neftel module scores per cell (mean within-patient z over module genes)
    MS = {k: np.stack([Z[:, midx[m]].mean(1) for m in MODS], 1) for k, (Z, _) in pats.items()}
    sgn = np.array([SGN[m] for m in MODS], dtype=np.float32)
    # Neftel axis exactly as the benchmark: mean over all MES1/2 genes (+) and NPC1/2,OPC genes (-) of z*weight
    pos = np.concatenate([midx["MES1"], midx["MES2"]]); neg = np.concatenate([midx["NPC1MM"], midx["NPC2MM"], midx["OPC"]])
    NEF = {k: (Z[:, pos].sum(1) - Z[:, neg].sum(1)) / (len(pos) + len(neg)) for k, (Z, _) in pats.items()}
    keys_all = sorted(pats)
    kname = lambda k: f"{k[0]}|{k[1]}"

    res = {kname(k): {} for k in keys_all}
    for k in keys_all:
        res[kname(k)]["neftel"] = float(roc_auc_score(pats[k][1], NEF[k]))
    prior = json.loads(PRIOR.read_text())
    for k in keys_all:
        res[kname(k)]["prior_L1"] = prior["model_per_patient_auc"][kname(k)]
    folds = {}

    # ------------- idea A -------------
    def fitA(smp, gsel, C):
        X = gather(smp, {k: pats[k][0][:, gsel] for k in pats}) if False else np.vstack([pats[k][0][i][:, gsel] for k, i, _, _ in smp])
        s = np.concatenate([NEF[k][i] for k, i, _, _ in smp]); y, w = lab(smp)
        sd_s = s.std() + 1e-9
        sm = s - s.mean()
        beta = (X - X.mean(0)).T @ sm / (sm @ sm + 1e-9)
        R = X - np.outer(s, beta)
        m = LogisticRegression(penalty="l1", C=C, solver="liblinear", max_iter=2000)
        m.fit(R, y, sample_weight=w * len(y))
        g = R @ m.coef_.ravel()
        return dict(beta=beta, coef=m.coef_.ravel(), sd_s=sd_s, sd_g=g.std() + 1e-9, gsel=gsel)

    def scoreA(mod, k, lam):
        Z = pats[k][0][:, mod["gsel"]]; s = NEF[k]
        R = Z - np.outer(s, mod["beta"])
        return s / mod["sd_s"] + lam * (R @ mod["coef"]) / mod["sd_g"]

    # ------------- idea C -------------
    def mkC(cfg):
        kind, p = cfg
        if kind == "poly":
            return make_pipeline(StandardScaler(), PolynomialFeatures(2, include_bias=False), StandardScaler(),
                                 LogisticRegression(C=p, max_iter=2000))
        return HistGradientBoostingClassifier(max_depth=p, max_iter=60, learning_rate=0.05, min_samples_leaf=50, random_state=0)
    C_CFG = [("poly", 0.01), ("poly", 0.1), ("poly", 1.0), ("hgb", 2), ("hgb", 3)]

    def fitC(smp, cfg):
        X = np.vstack([MS[k][i] for k, i, _, _ in smp]); y, w = lab(smp)
        m = mkC(cfg)
        if cfg[0] == "poly":
            m.fit(X, y, logisticregression__sample_weight=w * len(y))
        else:
            m.fit(X, y, sample_weight=w * len(y))
        return m

    # ------------- idea D -------------
    def prepD(smp, gsel_d):
        X = np.vstack([pats[k][0][i][:, gsel_d] for k, i, _, _ in smp])
        return np.hstack([np.clip(X, 0, None), np.clip(-X, 0, None)])

    def fitD(smp, gsel_d, k, C):
        Xp = prepD(smp, gsel_d); y, w = lab(smp)
        nmf = NMF(n_components=k, init="nndsvda", max_iter=150, tol=1e-3, random_state=0)
        H = nmf.fit_transform(Xp)
        sc = StandardScaler().fit(np.log1p(H))
        lr = LogisticRegression(C=C, max_iter=2000).fit(sc.transform(np.log1p(H)), y, sample_weight=w * len(y))
        return nmf, sc, lr

    def scoreD(mod, k, gsel_d):
        nmf, sc, lr = mod
        Z = pats[k][0][:, gsel_d]
        Xp = np.hstack([np.clip(Z, 0, None), np.clip(-Z, 0, None)])
        return lr.decision_function(sc.transform(np.log1p(nmf.transform(Xp))))

    for held in cohorts:
        train = [k for k in keys_all if k[0] != held]; test = [k for k in keys_all if k[0] == held]
        tcoh = sorted({k[0] for k in train})
        Zt = np.vstack([pats[k][0] for k in train])
        det = (Zt > Zt.min(0) + 1e-3).mean(0) >= DET
        gsel = np.where(det)[0]
        # detection-rank top genes for NMF (training only)
        detfrac = (Zt > Zt.min(0) + 1e-3).mean(0)
        gsel_d = np.argsort(-detfrac)[:NG_D]
        del Zt
        # ---- inner LOCO scoring ----
        innerA = {(C, l): [] for C in C_A for l in LAM_A}
        innerC = {c: [] for c in C_CFG}
        innerD = {(kk, C): [] for kk in K_D for C in C_D}
        for ih in tcoh:
            itr = [k for k in train if k[0] != ih]; ite = [k for k in train if k[0] == ih]
            smp = sample(itr, pats, rng, CAP)
            for C in C_A:
                mod = fitA(smp, gsel, C)
                for l in LAM_A:
                    innerA[(C, l)].append(np.mean(pauc(lambda k: scoreA(mod, k, l), pats, ite)))
            for c in C_CFG:
                m = fitC(smp, c)
                innerC[c].append(np.mean(pauc(lambda k: m.decision_function(MS[k]), pats, ite)))
            smpd = sample(itr, pats, rng, CAP_NMF)
            for kk in K_D:
                for C in C_D:
                    mod = fitD(smpd, gsel_d, kk, C)
                    innerD[(kk, C)].append(np.mean(pauc(lambda k: scoreD(mod, k, gsel_d), pats, ite)))
        mA = {c: float(np.mean(v)) for c, v in innerA.items()}
        mC = {c: float(np.mean(v)) for c, v in innerC.items()}
        mD = {c: float(np.mean(v)) for c, v in innerD.items()}
        # inner Neftel reference (for reporting)
        inner_nef = float(np.mean([np.mean([roc_auc_score(pats[k][1], NEF[k]) for k in train if k[0] == ih]) for ih in tcoh]))
        bA = max(mA, key=lambda c: (mA[c], -c[1], -c[0])); bC = max(mC, key=lambda c: mC[c]); bD = max(mD, key=lambda c: mD[c])
        smp = sample(train, pats, rng, CAP); smpd = sample(train, pats, rng, CAP_NMF)
        modA = fitA(smp, gsel, bA[0]); modC = fitC(smp, bC); modD = fitD(smpd, gsel_d, bD[0], bD[1])
        folds[held] = {"A_choice": {"C": bA[0], "lam": bA[1]}, "C_choice": list(bC), "D_choice": {"k": bD[0], "C": bD[1]},
                       "inner_auc_best": {"A": mA[bA], "C": mC[bC], "D": mD[bD], "neftel": inner_nef},
                       "A_lam0_inner": mA[(bA[0], 0.0)], "A_n_nonzero": int((modA["coef"] != 0).sum()), "n_genes_used": int(len(gsel))}
        for k in test:
            res[kname(k)]["A_neftel_residual"] = float(roc_auc_score(pats[k][1], scoreA(modA, k, bA[1])))
            res[kname(k)]["C_state_nonlinear"] = float(roc_auc_score(pats[k][1], modC.decision_function(MS[k])))
            res[kname(k)]["D_nmf_programs"] = float(roc_auc_score(pats[k][1], scoreD(modD, k, gsel_d)))
        print(held, folds[held], f"{time.time()-t0:.0f}s", flush=True)

    # ------------- stats -------------
    pk = [kname(k) for k in keys_all]
    methods = ["neftel", "prior_L1", "A_neftel_residual", "C_state_nonlinear", "D_nmf_programs"]
    nef = np.array([res[p]["neftel"] for p in pk])
    summ = {}
    for m in methods:
        v = np.array([res[p][m] for p in pk])
        d = v - nef
        row = {"mean_auc": float(v.mean()), "mean_diff_vs_neftel": float(d.mean()), "n_gt_neftel": int((d > 0).sum()), "n_patients": len(pk)}
        if m != "neftel" and np.any(d != 0):
            row["wilcoxon_p_greater"] = float(wilcoxon(v, nef, alternative="greater").pvalue)
            row["wilcoxon_p_two_sided"] = float(wilcoxon(v, nef).pvalue)
        # cohort-averaged sensitivity
        cm = {c: float(np.mean([res[p][m] - res[p]["neftel"] for p in pk if p.startswith(c + "|")])) for c in cohorts}
        row["mean_diff_by_cohort"] = cm
        row["cohort_avg_auc"] = float(np.mean([np.mean([res[p][m] for p in pk if p.startswith(c + "|")]) for c in cohorts]))
        summ[m] = row
    new = ["A_neftel_residual", "C_state_nonlinear", "D_nmf_programs"]
    order = sorted(new, key=lambda m: summ[m]["wilcoxon_p_greater"])
    for r, m in enumerate(order):  # Holm over the 3 new ideas
        summ[m]["holm_p_greater"] = float(min(1.0, summ[m]["wilcoxon_p_greater"] * (len(new) - r)))
    best = max(new, key=lambda m: summ[m]["mean_auc"])
    out = {"n_patients": len(pk), "cohorts": cohorts, "per_patient_auc": res, "summary": summ, "folds": folds, "best_new_idea": best,
           "verdict": "WIN" if (summ[best]["mean_auc"] > summ["neftel"]["mean_auc"] and summ[best]["holm_p_greater"] < 0.05) else "NO WIN",
           "data_status": "development data only (5 training cohorts, all seen before); fresh test pending new data",
           "input_sha256": {"cache.npz": sha(CACHE), "prior_result.json": sha(PRIOR)}, "code_sha256": {"v2": sha(__file__)},
           "runtime_s": time.time() - t0}
    OUT.write_text(json.dumps(out, indent=2))
    print(json.dumps({"summary": summ, "best": best, "verdict": out["verdict"]}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
