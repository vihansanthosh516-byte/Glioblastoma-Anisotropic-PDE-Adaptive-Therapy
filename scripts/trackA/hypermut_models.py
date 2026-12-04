"""Track A hypermutation-at-recurrence dev pipeline, step 2: models + repeated CV.

DEVELOPMENT, EXPLORATORY. GLASS is a spent development cohort. No tuning: L2 logistic
regression, C = 1.0, class_weight balanced. Imputation (median + missing flag), the
MYC-target score z-scoring and feature scaling are all fit on the training indices of
each fold only.

Evaluation: repeated stratified 3-fold CV, 100 repeats, seed 20261204. Per repeat the
out-of-fold predictions are pooled and AUROC computed. Reported AUROC = mean over repeats.
95% CI: B bootstrap resamples of patients (same resamples for all models, so differences
are paired); for each resample the pooled-OOF AUROC is averaged over the 100 repeats; CI is
the 2.5/97.5 percentile of those B values. Differences NEW - baseline use the same machinery.

Primary analysis cohort: IDH-wt by the glass_pairs.py definition (sample-level IDHwt; n=97).
Sensitivity: all 102 patients with IDH-wt from merged patient/sample attributes.

Run:  python scripts/trackA/hypermut_models.py
"""
import csv
import datetime
import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold

PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = PROJECT_ROOT / "output" / "trackA_hypermut_dev_2026-12-04"
STATUS = "development, exploratory"
SEED = 20261204
N_SPLITS, N_REPEATS, N_BOOT = 3, 100, 1000

MMR = ["expr_MSH6", "expr_MSH2", "expr_MLH1", "expr_PMS2"]
CYC_TERMS = ["cycles", "cycles_missing", "cycles_zero", "mgmt_x_cycles"]

FEATURE_SETS = {
    "B1_MGMT": ["mgmt", "mgmt_missing"],
    "B2_MGMT_cycles": ["mgmt", "mgmt_missing", "cycles", "cycles_missing", "cycles_zero"],
    "B3_CELLO2_features": ["expr_MKI67", "myc_gain", "myc_target_score", "cdkn2a_del"],
    "NEW": MMR + ["expr_RAD18", "expr_MKI67", "myc_target_score", "mgmt", "mgmt_missing"] + CYC_TERMS,
}
BASELINES = ["B1_MGMT", "B2_MGMT_cycles", "B3_CELLO2_features"]


def _drop(cols, names):
    return [c for c in cols if c not in names]


ABLATIONS = {
    "NEW_minus_MMR": _drop(FEATURE_SETS["NEW"], MMR),
    "NEW_minus_RAD18": _drop(FEATURE_SETS["NEW"], ["expr_RAD18"]),
    "NEW_minus_MKI67": _drop(FEATURE_SETS["NEW"], ["expr_MKI67"]),
    "NEW_minus_MYC_target": _drop(FEATURE_SETS["NEW"], ["myc_target_score"]),
    "NEW_minus_cycles_terms": _drop(FEATURE_SETS["NEW"], CYC_TERMS),
}


# --------------------------------------------------------------------------- data
def _num(x):
    return np.nan if x in ("", None) else float(x)


def load_cohort(path=None):
    path = path or OUT_DIR / "cohort.tsv"
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    meta = json.load(open(OUT_DIR / "cohort_meta.json"))
    hm = meta["hallmark_genes"]
    d = {
        "patient_id": [r["patient_id"] for r in rows],
        "y": np.array([int(r["label"]) for r in rows]),
        "idh_sl": np.array([int(r["idh_sample_level_wt"]) for r in rows]),
        "mgmt": np.array([_num(r["mgmt"]) for r in rows]),
        "cycles": np.array([_num(r["tmz_cycles"]) for r in rows]),
        "myc_gain": np.array([_num(r["myc_gain"]) for r in rows]),
        "cdkn2a_del": np.array([_num(r["cdkn2a_del"]) for r in rows]),
    }
    for g in ["MSH6", "MSH2", "MLH1", "PMS2", "RAD18", "MKI67", "MGMT", "MYC", "CDKN2A"]:
        d["expr_" + g] = np.array([_num(r["expr_" + g]) for r in rows])
    d["hallmark"] = np.array([[_num(r["expr_" + g]) for g in hm] for r in rows])
    return d


def subset(d, idx):
    out = {}
    for k, v in d.items():
        out[k] = [v[i] for i in idx] if isinstance(v, list) else v[idx]
    return out


# ------------------------------------------------------- in-fold feature construction
class FoldFeatures:
    """fit() uses ONLY the rows passed to it; transform() applies those stored statistics."""

    NUMERIC_IMPUTE = ["mgmt", "cycles", "myc_gain", "cdkn2a_del"]
    GENES = ["expr_MSH6", "expr_MSH2", "expr_MLH1", "expr_PMS2", "expr_RAD18", "expr_MKI67"]

    def fit(self, d):
        self.med = {k: float(np.nanmedian(d[k])) if np.isfinite(d[k]).any() else 0.0
                    for k in self.NUMERIC_IMPUTE}
        self.hm_mu = np.nanmean(d["hallmark"], axis=0)
        sd = np.nanstd(d["hallmark"], axis=0)
        self.hm_sd = np.where(sd > 0, sd, 1.0)
        self.hm_med = np.nanmedian(d["hallmark"], axis=0)
        self.gene_med = {g: float(np.nanmedian(d[g])) for g in self.GENES}
        raw = self._raw(d)
        self.mu = {k: float(v.mean()) for k, v in raw.items()}
        self.sd = {k: (float(v.std()) if v.std() > 0 else 1.0) for k, v in raw.items()}
        return self

    def _raw(self, d):
        c = {}
        for k in self.NUMERIC_IMPUTE:
            x = np.array(d[k], dtype=float)
            miss = ~np.isfinite(x)
            x = np.where(miss, self.med[k], x)
            c[k] = x
            if k == "mgmt":
                c["mgmt_missing"] = miss.astype(float)
            if k == "cycles":
                c["cycles_missing"] = miss.astype(float)
                c["cycles_zero"] = ((x == 0) & ~miss).astype(float)
        for g in self.GENES:
            x = np.array(d[g], dtype=float)
            c[g] = np.where(np.isfinite(x), x, self.gene_med[g])
        hm = np.array(d["hallmark"], dtype=float)
        hm = np.where(np.isfinite(hm), hm, self.hm_med)
        c["myc_target_score"] = ((hm - self.hm_mu) / self.hm_sd).mean(axis=1)
        c["mgmt_x_cycles"] = c["mgmt"] * c["cycles"]
        return c

    def transform(self, d, names):
        raw = self._raw(d)
        return np.column_stack([(raw[n] - self.mu[n]) / self.sd[n] for n in names])


def fit_predict(d, tr, te, names):
    """Fit on tr, return decision scores for te. Everything learned from tr only."""
    ff = FoldFeatures().fit(subset(d, tr))
    clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000)
    clf.fit(ff.transform(subset(d, tr), names), d["y"][tr])
    return clf.decision_function(ff.transform(subset(d, te), names))


# ----------------------------------------------------------------------- evaluation
def get_splits(y):
    rskf = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=SEED)
    sp = list(rskf.split(np.zeros(len(y)), y))
    return [sp[r * N_SPLITS:(r + 1) * N_SPLITS] for r in range(N_REPEATS)]


def oof_predictions(d, names, splits):
    n = len(d["y"])
    out = np.zeros((N_REPEATS, n))
    for r, folds in enumerate(splits):
        for tr, te in folds:
            out[r, te] = fit_predict(d, tr, te, names)
    return out


def auroc_resampled(pred, y, idx):
    """AUROC for each bootstrap resample idx (B, n); pred (n,)."""
    p, yy = pred[idx], y[idx]
    ranks = rankdata(p, axis=1)
    npos = yy.sum(axis=1)
    nneg = yy.shape[1] - npos
    return ((ranks * yy).sum(axis=1) - npos * (npos + 1) / 2) / (npos * nneg)


def auroc_point(pred, y):
    r = rankdata(pred)
    npos = y.sum()
    return float((r[y == 1].sum() - npos * (npos + 1) / 2) / (npos * (len(y) - npos)))


def boot_indices(y, rng):
    n = len(y)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    ok = (y[idx].sum(axis=1) > 0) & (y[idx].sum(axis=1) < n)
    return idx[ok]


def summarize(oof, y, idx):
    pt = np.array([auroc_point(oof[r], y) for r in range(N_REPEATS)])
    bm = np.mean([auroc_resampled(oof[r], y, idx) for r in range(N_REPEATS)], axis=0)
    return pt, bm


def ci(a):
    lo, hi = np.percentile(a, [2.5, 97.5])
    return [round(float(lo), 4), round(float(hi), 4)]


def run_cohort(d, label):
    y = d["y"]
    splits = get_splits(y)
    rng = np.random.default_rng(SEED)
    idx = boot_indices(y, rng)
    res = {"n": int(len(y)), "n_events": int(y.sum()), "n_boot_valid": int(len(idx)),
           "cohort": label, "models": {}, "diffs_NEW_minus_baseline": {},
           "ablations": {}}
    store = {}
    allsets = dict(FEATURE_SETS)
    allsets.update(ABLATIONS)
    for name, cols in allsets.items():
        oof = oof_predictions(d, cols, splits)
        pt, bm = summarize(oof, y, idx)
        store[name] = (pt, bm)
        entry = {"features": cols, "auroc_mean": round(float(pt.mean()), 4), "auroc_ci95": ci(bm),
                 "auroc_sd_across_repeats": round(float(pt.std()), 4)}
        (res["models"] if name in FEATURE_SETS else res["ablations"])[name] = entry
    npt, nbm = store["NEW"]
    for b in BASELINES:
        bpt, bbm = store[b]
        res["diffs_NEW_minus_baseline"][b] = {
            "diff_mean": round(float((npt - bpt).mean()), 4), "diff_ci95": ci(nbm - bbm)}
    for a in ABLATIONS:
        apt, abm = store[a]
        res["ablations"][a]["diff_NEW_minus_ablated_mean"] = round(float((npt - apt).mean()), 4)
        res["ablations"][a]["diff_NEW_minus_ablated_ci95"] = ci(nbm - abm)
    return res


def write_results_md(m):
    L = [f"# Track A hypermutation-at-recurrence, GLASS ({m['status']})", "",
         f"Status: {m['status']}. GLASS is a spent development cohort; nothing here is confirmatory. "
         f"Generated {m['timestamp']}. Seed {m['seed']}.", "",
         "Model: L2 logistic regression, C=1.0, class_weight balanced, no tuning; imputation, "
         "scaling and MYC-target z-scoring fit inside folds. 3-fold stratified CV x 100 repeats; "
         "AUROC = mean over repeats of pooled out-of-fold AUROC; 95% CI = patient bootstrap "
         f"({N_BOOT} resamples, averaged over repeats).", ""]
    for key, title in (("primary", "Primary cohort"), ("sensitivity", "Sensitivity cohort")):
        r = m[key]
        L += [f"## {title}: {r['cohort']} (n={r['n']}, events={r['n_events']})", "",
              "| model | AUROC | 95% CI |", "|---|---|---|"]
        for k, v in r["models"].items():
            L.append(f"| {k} | {v['auroc_mean']:.3f} | {v['auroc_ci95'][0]:.3f} to {v['auroc_ci95'][1]:.3f} |")
        L += ["", "NEW minus baseline (paired):", "", "| baseline | diff | 95% CI |", "|---|---|---|"]
        for k, v in r["diffs_NEW_minus_baseline"].items():
            L.append(f"| {k} | {v['diff_mean']:+.3f} | {v['diff_ci95'][0]:+.3f} to {v['diff_ci95'][1]:+.3f} |")
        L += ["", "Ablations (NEW minus block):", "", "| ablated model | AUROC | NEW minus ablated (95% CI) |",
              "|---|---|---|"]
        for k, v in r["ablations"].items():
            L.append(f"| {k} | {v['auroc_mean']:.3f} | {v['diff_NEW_minus_ablated_mean']:+.3f} "
                     f"({v['diff_NEW_minus_ablated_ci95'][0]:+.3f} to {v['diff_NEW_minus_ablated_ci95'][1]:+.3f}) |")
        L.append("")
    L += ["## Limits", "",
          "- 12 events: every interval is wide; point differences are not evidence of benefit.",
          "- Cycles x hypermutation cross-tab in GLASS was seen before modelling, so any cycles "
          "effect is post hoc / exploratory.",
          "- Most hypermutation is acquired during TMZ, so a primary-tumor score may be weak.",
          "- CELLO2 re-implementation is a feature-level approximation, not CELLO2 itself.",
          "- Label mixes the 2019 flag with a count >= 361 gap rule; CELLO2 pairs may overlap GLASS (unverified).", ""]
    (OUT_DIR / "results.md").write_text("\n".join(L), encoding="utf-8")


def main():
    d = load_cohort()
    keep = np.where(d["idh_sl"] == 1)[0]
    prim = run_cohort(subset(d, keep), "IDHwt (sample-level, glass_pairs.py definition)")
    sens = run_cohort(d, "IDHwt (merged patient/sample attributes)")
    m = {"status": STATUS, "seed": SEED, "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
         "n": prim["n"], "n_events": prim["n_events"],
         "cv": {"scheme": "repeated stratified k-fold", "n_splits": N_SPLITS, "n_repeats": N_REPEATS,
                "n_boot": N_BOOT},
         "model": "L2 logistic regression, C=1.0, class_weight=balanced, no tuning",
         "primary": prim, "sensitivity": sens}
    json.dump(m, open(OUT_DIR / "metrics.json", "w"), indent=1)
    write_results_md(m)
    print(json.dumps({k: m["primary"][k] for k in ("n", "n_events")}))
    for k, v in prim["models"].items():
        print(k, v["auroc_mean"], v["auroc_ci95"])
    print("diffs", json.dumps(prim["diffs_NEW_minus_baseline"]))
    print("wrote", OUT_DIR / "metrics.json")


if __name__ == "__main__":
    main()
