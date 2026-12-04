"""Track A hypermutation dev: is the MGMT signal methylation, missingness, or expression?

DEVELOPMENT, EXPLORATORY. Same CV/model as hypermut_models.py (repeated stratified 3-fold,
100 repeats, seed 20261204, L2 logistic C=1, class_weight balanced, patient bootstrap 1000).
Models fixed in advance, no tuning:
  M1 MGMT methylation only (rows with MGMT missing dropped)
  M2 MGMT-missing flag only (all rows)
  M3 MGMT expression (log2 RNA, primary) only, continuous
  M4 MGMT expression + methylation + missing flag
Imputation (median) and scaling are fit on training indices of each fold only.
Primary cohort: sample-level IDHwt (n=97).

Run:  py -3.14 scripts/trackA/hypermut_mgmt_check.py
"""
import csv
import datetime
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hypermut_models as hm  # noqa: E402

PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = PROJECT_ROOT / "output" / "trackA_hypermut_mgmt_check_2026-12-04"
SRC_DIR = hm.OUT_DIR
SEED, N_REPEATS, N_BOOT = hm.SEED, hm.N_REPEATS, hm.N_BOOT

MODELS = {
    "M1_methylation_only": ["mgmt"],
    "M2_missing_flag_only": ["mgmt_missing"],
    "M3_expression_only": ["expr_MGMT"],
    "M4_expr_plus_meth_plus_flag": ["expr_MGMT", "mgmt", "mgmt_missing"],
}


def build(d, tr_idx, idx):
    """Return raw feature dict for rows idx, using medians from tr_idx."""
    med = {k: float(np.nanmedian(d[k][tr_idx])) if np.isfinite(d[k][tr_idx]).any() else 0.0
           for k in ("mgmt", "expr_MGMT")}
    out = {}
    m = d["mgmt"][idx]
    out["mgmt_missing"] = (~np.isfinite(m)).astype(float)
    out["mgmt"] = np.where(np.isfinite(m), m, med["mgmt"])
    e = d["expr_MGMT"][idx]
    out["expr_MGMT"] = np.where(np.isfinite(e), e, med["expr_MGMT"])
    return out


def fit_predict(d, tr, te, names):
    ftr = build(d, tr, tr)
    fte = build(d, tr, te)
    Xtr = np.column_stack([ftr[n] for n in names])
    Xte = np.column_stack([fte[n] for n in names])
    mu = Xtr.mean(axis=0)
    sd = Xtr.std(axis=0)
    sd = np.where(sd > 0, sd, 1.0)
    clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000)
    clf.fit((Xtr - mu) / sd, d["y"][tr])
    return clf.decision_function((Xte - mu) / sd)


def evaluate(d, names):
    y = d["y"]
    splits = hm.get_splits(y)
    idx = hm.boot_indices(y, np.random.default_rng(SEED))
    n = len(y)
    oof = np.zeros((N_REPEATS, n))
    for r, folds in enumerate(splits):
        for tr, te in folds:
            oof[r, te] = fit_predict(d, tr, te, names)
    pt, bm = hm.summarize(oof, y, idx)
    return {"features": names, "auroc_mean": round(float(pt.mean()), 4),
            "auroc_ci95": hm.ci(bm), "auroc_sd_across_repeats": round(float(pt.std()), 4)}


def count_table(raw_rows, keep_ids):
    c = Counter()
    for r in raw_rows:
        if r["patient_id"] not in keep_ids:
            continue
        raw = r["mgmt_raw"].strip()
        status = raw if raw in ("Methylated", "Unmethylated") else "Missing"
        c[(status, int(r["label"]))] += 1
    tab = {}
    for s in ("Methylated", "Unmethylated", "Missing"):
        tab[s] = {"hypermutant": c[(s, 1)], "not_hypermutant": c[(s, 0)],
                  "total": c[(s, 1)] + c[(s, 0)]}
    return tab


def main():
    d = hm.load_cohort()
    keep = np.where(d["idh_sl"] == 1)[0]
    dp = hm.subset(d, keep)
    res = {"status": "development, exploratory", "seed": SEED,
           "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
           "cv": {"n_splits": hm.N_SPLITS, "n_repeats": N_REPEATS, "n_boot": N_BOOT},
           "cohort": {"n": int(len(dp["y"])), "n_events": int(dp["y"].sum())}, "models": {}}
    for name, names in MODELS.items():
        if name == "M1_methylation_only":
            ok = np.where(np.isfinite(dp["mgmt"]))[0]
            sub = hm.subset(dp, ok)
            e = evaluate(sub, names)
            e["n"], e["n_events"] = int(len(sub["y"])), int(sub["y"].sum())
        else:
            e = evaluate(dp, names)
            e["n"], e["n_events"] = int(len(dp["y"])), int(dp["y"].sum())
        res["models"][name] = e
    with open(SRC_DIR / "cohort.tsv", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    ids = {dp["patient_id"][i] for i in range(len(dp["y"]))}
    res["count_table_mgmt_status_x_hypermutant"] = count_table(rows, ids)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(OUT_DIR / "metrics.json", "w"), indent=1)

    L = ["# Track A hypermutation: MGMT signal decomposition (development, exploratory)", "",
         f"Primary cohort IDH-wt n={res['cohort']['n']}, events={res['cohort']['n_events']}. "
         "Same CV, model and bootstrap as hypermut_models.py. 12 events: all intervals wide.", "",
         "| model | n | events | AUROC | 95% CI |", "|---|---|---|---|---|"]
    for k, v in res["models"].items():
        L.append(f"| {k} | {v['n']} | {v['n_events']} | {v['auroc_mean']:.3f} | "
                 f"{v['auroc_ci95'][0]:.3f} to {v['auroc_ci95'][1]:.3f} |")
    L += ["", "MGMT status x hypermutant:", "", "| status | hypermutant | not | total |", "|---|---|---|---|"]
    for s, v in res["count_table_mgmt_status_x_hypermutant"].items():
        L.append(f"| {s} | {v['hypermutant']} | {v['not_hypermutant']} | {v['total']} |")
    L.append("")
    (OUT_DIR / "results.md").write_text("\n".join(L), encoding="utf-8")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
