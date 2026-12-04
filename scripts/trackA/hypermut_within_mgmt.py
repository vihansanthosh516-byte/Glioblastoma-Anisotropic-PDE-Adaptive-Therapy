"""Track A: within-MGMT-low/methylated subgroup, who becomes hypermutant? DEVELOPMENT, EXPLORATORY.

Subgroup = IDHwt (sample-level) AND (MGMT methylated OR (MGMT missing AND expr_MGMT < cohort median)).
Cohort median = median expr_MGMT over all IDHwt patients in cohort.tsv (fixed before outcomes).
One pre-specified candidate: score = mean z(MSH6,MSH2,MLH1,PMS2) + z(MKI67); features score + cycles.
Compared with cycles alone and null AUROC 0.5. L2 logistic C=1, no tuning, repeated stratified
3-fold x100, seed 20261204. z-scoring/imputation fit inside folds. If events < 6: not testable.
"""
import datetime
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold

ROOT = Path(__file__).resolve().parents[2]
COHORT = ROOT / "output" / "trackA_hypermut_dev_2026-12-04" / "cohort.tsv"
OUT = ROOT / "output" / "trackA_hypermut_within_mgmt_2026-12-04"
SEED, NSPLIT, NREP, NBOOT = 20261204, 3, 100, 1000
MMR = ["expr_MSH6", "expr_MSH2", "expr_MLH1", "expr_PMS2"]


def build(d):
    med = d["expr_MGMT"].median()
    meth = d["mgmt"] == 1
    low_missing = d["mgmt"].isna() & (d["expr_MGMT"] < med)
    sub = d[meth | low_missing].copy()
    return sub, med, int(meth.sum()), int(low_missing.sum())


def feats(tr, te, kind):
    """Return scaled train/test matrices; all stats from train only."""
    def zs(col):
        m, s = tr[col].mean(), tr[col].std(ddof=0) or 1.0
        return (tr[col] - m) / s, (te[col] - m) / s
    parts_tr, parts_te = [], []
    if kind == "NEW":
        ztr = np.zeros(len(tr)); zte = np.zeros(len(te))
        for c in MMR:
            a, b = zs(c); ztr += a.values / 4; zte += b.values / 4
        a, b = zs("expr_MKI67")
        sc_tr, sc_te = ztr + a.values, zte + b.values
        m, s = sc_tr.mean(), sc_tr.std() or 1.0
        parts_tr.append((sc_tr - m) / s); parts_te.append((sc_te - m) / s)
    if kind in ("NEW", "CYC"):
        med = tr["tmz_cycles"].median()
        med = 0.0 if np.isnan(med) else med
        ctr = tr["tmz_cycles"].fillna(med).values; cte = te["tmz_cycles"].fillna(med).values
        m, s = ctr.mean(), ctr.std() or 1.0
        parts_tr.append((ctr - m) / s); parts_te.append((cte - m) / s)
        parts_tr.append(tr["tmz_cycles"].isna().values.astype(float)); parts_te.append(te["tmz_cycles"].isna().values.astype(float))
    if kind == "SCORE":
        ztr = np.zeros(len(tr)); zte = np.zeros(len(te))
        for c in MMR:
            a, b = zs(c); ztr += a.values / 4; zte += b.values / 4
        a, b = zs("expr_MKI67")
        sc_tr, sc_te = ztr + a.values, zte + b.values
        m, s = sc_tr.mean(), sc_tr.std() or 1.0
        parts_tr.append((sc_tr - m) / s); parts_te.append((sc_te - m) / s)
    return np.column_stack(parts_tr), np.column_stack(parts_te)


def oof(d, kind):
    y = d["label"].values
    P = np.full((NREP, len(d)), np.nan)
    rskf = RepeatedStratifiedKFold(n_splits=NSPLIT, n_repeats=NREP, random_state=SEED)
    for i, (a, b) in enumerate(rskf.split(np.zeros(len(y)), y)):
        r = i // NSPLIT
        Xa, Xb = feats(d.iloc[a], d.iloc[b], kind)
        m = LogisticRegression(C=1.0, class_weight="balanced", max_iter=1000).fit(Xa, y[a])
        P[r, b] = m.predict_proba(Xb)[:, 1]
    return P


def auc_mean(P, y, idx=None):
    idx = np.arange(len(y)) if idx is None else idx
    yy = y[idx]
    if yy.min() == yy.max():
        return np.nan
    return float(np.mean([roc_auc_score(yy, P[r, idx]) for r in range(P.shape[0])]))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(COHORT, sep="\t")
    d = d[d["idh_sample_level_wt"] == 1].reset_index(drop=True)
    sub, med, n_meth, n_low = build(d)
    n, ev = len(sub), int(sub["label"].sum())
    lines = [f"# Track A hypermutation within MGMT-methylated/low (development, exploratory)\n",
             f"Generated {datetime.datetime.now():%Y-%m-%dT%H:%M:%S}. Seed {SEED}.\n",
             f"IDHwt cohort n={len(d)}, events={int(d.label.sum())}; expr_MGMT cohort median={med:.3f}.",
             f"Subgroup: methylated n={n_meth}; MGMT-missing and expr_MGMT<median n={n_low}; total n={n}, events={ev}.",
             f"Subgroup complement (unmethylated, or missing with high expr): n={len(d)-n}, events={int(d.label.sum())-ev}.",
             f"Cycles recorded in subgroup: {int(sub.tmz_cycles.notna().sum())}/{n}.\n"]
    if ev < 6:
        lines.append("RESULT: not testable (events < 6).")
        (OUT / "results.md").write_text("\n".join(lines), encoding="utf-8")
        print("\n".join(lines)); return
    y = sub["label"].values
    res = {"n": n, "events": ev, "median_expr_MGMT": med, "n_methylated": n_meth, "n_missing_low": n_low}
    P = {k: oof(sub, k) for k in ("CYC", "SCORE", "NEW")}
    rng = np.random.default_rng(SEED)
    boots = {k: [] for k in P}
    for _ in range(NBOOT):
        idx = rng.integers(0, n, n)
        if y[idx].min() == y[idx].max():
            continue
        for k in P:
            boots[k].append(auc_mean(P[k], y, idx))
    boots = {k: np.array(v) for k, v in boots.items()}
    nb = len(boots["NEW"])
    ci = lambda a: (float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5)))
    names = {"CYC": "cycles alone", "SCORE": "score alone (extra)", "NEW": "candidate: score + cycles"}
    lines += [f"Model: L2 logistic C=1, balanced, no tuning; 3-fold x{NREP}; bootstrap {nb} valid resamples (patient-level).\n",
              "| model | AUROC | 95% CI | CI excludes 0.5 |", "|---|---|---|---|"]
    for k in P:
        a = auc_mean(P[k], y); lo, hi = ci(boots[k])
        res[k] = {"auroc": a, "ci": [lo, hi]}
        lines.append(f"| {names[k]} | {a:.3f} | {lo:.3f} to {hi:.3f} | {'yes' if lo > 0.5 else 'no'} |")
    dd = boots["NEW"] - boots["CYC"]; lo, hi = ci(dd)
    diff = res["NEW"]["auroc"] - res["CYC"]["auroc"]
    res["diff_new_minus_cycles"] = {"diff": diff, "ci": [lo, hi]}
    lines += ["", f"Candidate minus cycles alone: {diff:+.3f} (95% CI {lo:+.3f} to {hi:+.3f}).", "",
              "Limits: small n and few events; subgroup rule seen with outcome counts only (not tuned); cycles missing in many; "
              "GLASS spent/dev cohort; label mixes 2019 flag with count>=361 rule; exploratory, no clinical claim."]
    (OUT / "results.md").write_text("\n".join(lines), encoding="utf-8")
    (OUT / "results.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    sub[["patient_id", "label", "mgmt_raw", "expr_MGMT", "tmz_cycles"]].to_csv(OUT / "subgroup.tsv", sep="\t", index=False)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
