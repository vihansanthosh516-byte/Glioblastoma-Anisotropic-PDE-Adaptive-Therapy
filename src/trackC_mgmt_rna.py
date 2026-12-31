"""Track C: RNA-based MGMT promoter caller that accounts for non-tumour MGMT (gate: paper/trackC_solve_gates_2026-12-11.md).

Usage:
  python src/trackC_mgmt_rna.py dev     # CGGA 693 batch only, repeated CV, all baselines + method variants
  python src/trackC_mgmt_rna.py test    # only after the prereg is committed; fits on 693, scores 325 once
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold

ROOT = Path(__file__).resolve().parent.parent
CGGA = Path(os.environ.get("CGGA_DIR", ROOT / "data" / "external" / "cgga"))
OUT_DEV = ROOT / "output" / "trackC_mgmt_rna_dev"
OUT_TEST = ROOT / "output" / "trackC_mgmt_rna_test"
SEED = 20261211

# Non-tumour compartment markers, fixed from cell-type marker literature before data were opened.
MARKERS = {
    "myeloid": ["PTPRC", "CD14", "CD163", "AIF1", "C1QA", "C1QB", "CSF1R", "TYROBP", "CX3CR1", "P2RY12"],
    "oligodendrocyte": ["MBP", "PLP1", "MOG", "MAG", "MOBP", "CLDN11"],
    "neuron": ["SNAP25", "SYT1", "GABRA1", "RBFOX3", "STMN2", "GAD1"],
    "vascular": ["PECAM1", "CLDN5", "VWF", "FLT1", "RGS5", "PDGFRB"],
    "tcell": ["CD3E", "CD2", "CD3D"],
}
ZHANG10 = ["ARHGAP21", "CECR2", "ENSA", "GPATCH8", "KIAA1109", "MGMT", "PCDHB13", "SELENOM", "SPAG9", "WDR6"]


def load(batch):
    raw = (CGGA / f"CGGA.mRNAseq_{batch}_clinical.20200506.txt").read_text(encoding="utf-8", errors="replace")
    lines = [l for l in raw.replace("\r\n", "\n").replace("\r", "\n").split("\n") if l.strip()]
    rows = [l.split("\t") for l in lines]
    clin = pd.DataFrame(rows[1:], columns=rows[0]).set_index("CGGA_ID")
    mg = clin["MGMTp_methylation_status"].str.strip()
    keep = (clin["Grade"].str.strip() == "WHO IV") & mg.isin(["methylated", "un-methylated"])
    clin = clin[keep].copy()
    clin["y"] = (mg[keep] == "methylated").astype(int)
    expr = pd.read_csv(CGGA / f"CGGA.mRNAseq_{batch}.RSEM-genes.20200506.txt", sep="\t", index_col=0)
    expr = expr.groupby(level=0).mean()
    ids = [i for i in clin.index if i in expr.columns]
    return clin.loc[ids], expr[ids]


def gene(expr, g):
    if g == "SELENOM" and g not in expr.index and "SELM" in expr.index:
        g = "SELM"
    return expr.loc[g].values.astype(float) if g in expr.index else None


def features(expr):
    lin = {k: np.nanmean([v for v in (gene(expr, g) for g in gs) if v is not None], axis=0) for k, gs in MARKERS.items()}
    f = pd.DataFrame({"mgmt_lin": gene(expr, "MGMT")}, index=expr.columns)
    for k, v in lin.items():
        f["lin_" + k] = v
        f["log_" + k] = np.log2(v + 1)
    f["log_mgmt"] = np.log2(f["mgmt_lin"] + 1)
    for g in ZHANG10:
        v = gene(expr, g)
        f["z10_" + g] = np.log2(v + 1) if v is not None else np.nan
    return f


def zcols(train, test, cols):
    mu, sd = train[cols].mean(), train[cols].std().replace(0, 1)
    return ((train[cols] - mu) / sd).values, ((test[cols] - mu) / sd).values


def logit(xtr, ytr, xte):
    m = LogisticRegression(C=1e4, max_iter=5000).fit(xtr, ytr)
    return m.predict_proba(xte)[:, 1]


COMP = list(MARKERS)


def fit_predict(name, ftr, ytr, fte, etr=None, ete=None):
    """Return a score where higher = more likely methylated."""
    if name == "B1_mgmt":
        return -fte["log_mgmt"].values
    if name == "B2_zhang10":
        cols = [c for c in ftr if c.startswith("z10_") and ftr[c].notna().all()]
        h, l = ftr.loc[ytr == 1, cols], ftr.loc[ytr == 0, cols]
        F = (h.mean() - l.mean()) / (h.std() + l.std())
        b = (h.mean() + l.mean()) / 2
        return ((fte[cols] - b) * F).sum(1).values / F.abs().sum()
    if name == "B3_enet":
        var = etr.var(1).sort_values(ascending=False).index[:2000]
        xtr, xte = (np.log2(e.loc[var].T.values + 1).astype(np.float32) for e in (etr, ete))
        mu, sd = xtr.mean(0), xtr.std(0) + 1e-9
        m = LogisticRegressionCV(Cs=[0.01, 0.03, 0.1, 0.3, 1], cv=3, penalty="elasticnet", l1_ratios=[0.5],
                                 solver="saga", max_iter=3000, scoring="roc_auc", random_state=SEED)
        m.fit((xtr - mu) / sd, ytr)
        return m.predict_proba((xte - mu) / sd)[:, 1]
    if name == "B4_mgmt_purity":
        ftr = ftr.assign(nontumour=ftr[["log_" + c for c in COMP]].mean(1))
        fte = fte.assign(nontumour=fte[["log_" + c for c in COMP]].mean(1))
        a, b = zcols(ftr, fte, ["log_mgmt", "nontumour"])
        return logit(a, ytr, b)
    if name == "B5_mgmt_compartments":
        a, b = zcols(ftr, fte, ["log_mgmt"] + ["log_" + c for c in COMP])
        return logit(a, ytr, b)
    if name.startswith("M"):
        # Linear mixture: MGMT_lin = tumour part + sum_k b_k * marker_k (b >= 0).
        # b is fitted by NNLS on methylated training tumours, where the tumour part is assumed near zero.
        Xm = ftr.loc[ytr == 1, ["lin_" + c for c in COMP]].values
        b, _ = nnls(np.column_stack([Xm, np.ones(len(Xm))]), ftr.loc[ytr == 1, "mgmt_lin"].values)
        def resid(f):
            return f["mgmt_lin"].values - np.column_stack([f[["lin_" + c for c in COMP]].values, np.ones(len(f))]) @ b
        rtr, rte = resid(ftr), resid(fte)
        if name == "M1_residual":
            return -rte
        # M2: residual on log scale, Gaussian class-conditional likelihood ratio (status-specific mean and variance).
        ltr, lte = np.arcsinh(rtr), np.arcsinh(rte)
        from scipy.stats import norm
        p = [(ltr[ytr == k].mean(), ltr[ytr == k].std() + 1e-6) for k in (0, 1)]
        return norm.logpdf(lte, *p[1]) - norm.logpdf(lte, *p[0])
    raise ValueError(name)


METHODS = ["B1_mgmt", "B2_zhang10", "B3_enet", "B4_mgmt_purity", "B5_mgmt_compartments", "M1_residual", "M2_residual_lr"]


def ids_only(batch):
    """Sample IDs from the expression header line. Reads no value and no label."""
    with (CGGA / f"CGGA.mRNAseq_{batch}.RSEM-genes.20200506.txt").open(encoding="utf-8") as f:
        return set(f.readline().strip().split("\t")[1:])


def cv_run(f, expr, y, repeats=10):
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=repeats, random_state=SEED)
    aucs = {m: [] for m in METHODS}
    for tr, te in cv.split(f, y):
        for m in METHODS:
            s = fit_predict(m, f.iloc[tr], y[tr], f.iloc[te], expr.iloc[:, tr], expr.iloc[:, te])
            aucs[m].append(roc_auc_score(y[te], s))
    return aucs


def timing():
    """One repeat on shuffled labels, to check speed and memory. Prints no AUC."""
    import time
    clin, expr = load("693")
    y = np.random.default_rng(SEED).permutation(clin["y"].values)
    t = time.time()
    cv_run(features(expr), expr, y, 1)
    print("n", len(y), "seconds per repeat, shuffled labels:", round(time.time() - t, 1))


def dev():
    clin, expr = load("693")
    assert not set(clin.index) & ids_only("325"), "A 325 patient is in development"
    f = features(expr)
    y = clin["y"].values
    aucs = cv_run(f, expr, y)
    res = {m: {"mean_auc": float(np.mean(v)), "sd_auc": float(np.std(v))} for m, v in aucs.items()}
    base = {m: r for m, r in res.items() if m.startswith("B")}
    best_b = max(base, key=lambda m: base[m]["mean_auc"])
    best_m = max((m for m in res if m.startswith("M")), key=lambda m: res[m]["mean_auc"])
    out = {"cohort": "CGGA mRNAseq_693, WHO IV, MGMT labelled", "n": int(len(y)), "n_methylated": int(y.sum()),
           "cv": "5-fold x 10 repeats, seed %d" % SEED, "results": res, "best_baseline": best_b, "best_method_variant": best_m,
           "delta_auc_best_method_vs_best_baseline": res[best_m]["mean_auc"] - res[best_b]["mean_auc"],
           "go_rule": "delta >= 0.05", "note": "dev only; variants M1/M2 both reported (selection on dev)"}
    out["go"] = bool(out["delta_auc_best_method_vs_best_baseline"] >= 0.05)
    d = np.array(aucs[best_m]) - np.array(aucs[best_b])
    out["paired_split_delta"] = {"mean": float(d.mean()), "sd": float(d.std()), "splits_better": int((d > 0).sum()), "splits": len(d)}
    k = ((clin["PRS_type"].str.strip() == "Primary") & (clin["IDH_mutation_status"].str.strip() == "Wildtype")).values
    if min(y[k].sum(), k.sum() - y[k].sum()) >= 20:
        sub = cv_run(f[k], expr.loc[:, k], y[k])
        out["secondary_primary_IDHwt"] = {"n": int(k.sum()), "n_methylated": int(y[k].sum()), "mean_auc": {m: float(np.mean(v)) for m, v in sub.items()}}
    OUT_DEV.mkdir(parents=True, exist_ok=True)
    (OUT_DEV / "dev_cv.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=FutureWarning)
    {"dev": dev, "timing": timing}[sys.argv[1]]()
