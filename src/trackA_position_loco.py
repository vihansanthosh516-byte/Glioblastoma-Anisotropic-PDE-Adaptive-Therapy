"""Track A position model, Task 3: locked leave-one-cohort-out (LOCO) benchmark.
Protocol: paper/trackA_position_prereg_LOCKED_2026-12-10.md. One run; refuses to overwrite.
"""
from __future__ import annotations
import hashlib, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
CACHE = ROOT / "output" / "trackA_position" / "cache.npz"
OUT = ROOT / "output" / "trackA_position" / "result.json"
C_GRID = [0.001, 0.003, 0.01, 0.03, 0.1]
FIT_CAP, SEED, N_NULL, DET = 300, 20261211, 1000, 0.05


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def load():
    z = np.load(CACHE, allow_pickle=True)
    genes = list(z["genes"])
    pats = {}
    for k in z.files:
        if k.startswith("Z|"):
            _, c, p = k.split("|")
            pats[(c, p)] = (z[k].astype(np.float32), z[f"y|{c}|{p}"].astype(int))
    return genes, pats


def training_matrix(pats, keys, rng):
    Xs, ys, ws = [], [], []
    for k in keys:
        Z, y = pats[k]
        for v in (1, 0):
            idx = rng.permutation(np.where(y == v)[0])[:FIT_CAP]
            Xs.append(Z[idx]); ys.append(np.full(len(idx), v)); ws.append(np.full(len(idx), 0.5 / len(idx)))
    return np.vstack(Xs), np.concatenate(ys), np.concatenate(ws)


def fit(X, y, w, C):
    m = LogisticRegression(penalty="l1", C=C, solver="liblinear", max_iter=2000)
    m.fit(X, y, sample_weight=w * len(y))
    return m


def mean_auc(model, pats, keys, gsel):
    return float(np.mean([roc_auc_score(pats[k][1], model.decision_function(pats[k][0][:, gsel])) for k in keys]))


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    genes, pats = load()
    gi = {g: i for i, g in enumerate(genes)}
    cohorts = sorted({c for c, _ in pats})
    rng = np.random.default_rng(SEED)
    import trackA_position_sigs as S
    bench = S.load_benchmarks()
    model_auc, folds = {}, {}
    for held in cohorts:
        train = [k for k in pats if k[0] != held]; test = [k for k in pats if k[0] == held]
        Zt = np.vstack([pats[k][0] for k in train])
        det = (Zt > Zt.min(0) + 1e-3).mean(0) >= DET
        gsel = np.where(det)[0]
        # inner leave-one-cohort-out over training cohorts to choose C
        inner = {}
        for C in C_GRID:
            sc = []
            for ih in sorted({k[0] for k in train}):
                itr = [k for k in train if k[0] != ih]; ite = [k for k in train if k[0] == ih]
                X, y, w = training_matrix(pats, itr, rng)
                m = fit(X[:, gsel], y, w, C)
                if not np.any(m.coef_):
                    sc.append(0.5); continue
                sc.append(mean_auc(m, pats, ite, gsel))
            inner[C] = float(np.mean(sc))
        bestC = max(C_GRID, key=lambda c: (inner[c], -c))
        X, y, w = training_matrix(pats, train, rng)
        m = fit(X[:, gsel], y, w, bestC)
        Ci = C_GRID.index(bestC)
        while not np.any(m.coef_) and Ci + 1 < len(C_GRID):
            Ci += 1; m = fit(X[:, gsel], y, w, C_GRID[Ci])
        coef = m.coef_.ravel()
        order = np.argsort(coef)
        folds[held] = {"C": C_GRID[Ci], "inner_auc": inner, "n_genes_used": int(len(gsel)), "n_nonzero": int((coef != 0).sum()),
                       "top_inside": [genes[gsel[i]] for i in order[::-1][:20] if coef[i] > 0],
                       "top_outside": [genes[gsel[i]] for i in order[:20] if coef[i] < 0]}
        for k in test:
            model_auc[f"{k[0]}|{k[1]}"] = float(roc_auc_score(pats[k][1], m.decision_function(pats[k][0][:, gsel])))
    keys = list(model_auc)
    # benchmarks on the same patients
    bauc, bmeta = {}, {}
    for name, sg in bench.items():
        u = [(gi[g], wgt) for g, wgt in sg if g in gi]
        bmeta[name] = len(u)
        if len(u) < 5:
            continue
        idx = np.array([i for i, _ in u]); wv = np.array([wt for _, wt in u], dtype=np.float32)
        bauc[name] = {k: float(roc_auc_score(pats[tuple(k.split("|"))][1], pats[tuple(k.split("|"))][0][:, idx] @ wv / len(wv))) for k in keys}
    means = {n: float(np.mean(list(v.values()))) for n, v in bauc.items()}
    best = max(means, key=means.get)
    mvec = np.array([model_auc[k] for k in keys]); bvec = np.array([bauc[best][k] for k in keys])
    wp = float(wilcoxon(mvec, bvec, alternative="greater").pvalue)
    # random 50-gene null
    nrng = np.random.default_rng(SEED + 1)
    null = []
    for _ in range(N_NULL):
        idx = nrng.choice(len(genes), 50, replace=False)
        null.append(np.mean([roc_auc_score(pats[tuple(k.split("|"))][1], pats[tuple(k.split("|"))][0][:, idx].mean(1)) for k in keys]))
    null = np.array(null)
    allfold = [g for f in folds.values() for g in f["top_inside"] + f["top_outside"]]
    stab = {g: allfold.count(g) for g in sorted(set(allfold), key=lambda g: -allfold.count(g))[:30]}
    res = {"n_patients": len(keys), "cohorts": cohorts, "model_per_patient_auc": model_auc,
           "model_mean_auc": float(mvec.mean()), "benchmark_mean_auc": dict(sorted(means.items(), key=lambda x: -x[1])),
           "benchmark_genes_found": bmeta, "benchmarks_missing": S.MISSING, "best_benchmark": best,
           "best_benchmark_per_patient_auc": bauc[best], "wilcoxon_model_gt_best_p": wp,
           "n_patients_model_gt_best": int((mvec > bvec).sum()),
           "random50_null_mean_auc": {"mean": float(null.mean()), "p95": float(np.quantile(null, 0.95)), "max": float(null.max())},
           "folds": folds, "top_gene_stability": stab}
    res["verdict"] = "WIN" if (mvec.mean() > means[best] and wp < 0.05) else "NO WIN"
    res["input_sha256"] = {"cache.npz": sha(CACHE)}
    res["code_sha256"] = {"loco": sha(__file__), "sigs": sha(ROOT / "src" / "trackA_position_sigs.py"),
                          "data": sha(ROOT / "src" / "trackA_position_data.py")}
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k not in ("input_sha256", "folds", "model_per_patient_auc", "best_benchmark_per_patient_auc")}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
