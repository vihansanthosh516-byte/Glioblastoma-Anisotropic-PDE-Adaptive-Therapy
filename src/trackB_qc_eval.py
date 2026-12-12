"""Track B QC: evaluate all QC scores against the real expert correction.
Dev:  .venv/Scripts/python.exe -W ignore src/trackB_qc_eval.py dev
Test: .venv/Scripts/python.exe -W ignore src/trackB_qc_eval.py test   (only after lock; reads output/trackB_qc/lock.json)
Primary: AURC (risk = 1 - mean Dice WT/TC/ET between auto and expert-corrected mask).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackB_qc_lib as L  # noqa: E402

OUT = L.PROJECT_ROOT / "output" / "trackB_qc"
SEED = 20261211
N_BOOT = 10000
MAJOR = 0.10  # risk > 0.10  <=> mean Dice < 0.90


def aurc(risk, pred):
    order = np.argsort(pred, kind="stable")
    r = np.asarray(risk)[order]
    return float((np.cumsum(r) / np.arange(1, len(r) + 1)).mean())


def get_truth(sids):
    rows = []
    for sid in sids:
        _, auto = L.load_upenn(sid)
        t = L.truth(sid, auto)
        t["sid"] = sid
        rows.append(t)
    return pd.DataFrame(rows)


def rank01(x):
    return (rankdata(x) - 1) / max(len(x) - 1, 1)


def all_scores(sc: pd.DataFrame) -> pd.DataFrame:
    """Predicted risk (higher = worse mask) for every baseline and method variant."""
    ref = pd.read_csv(OUT / "ref_shape.csv")
    shape_cols = [c for c in ref.columns if c != "bid"]
    tr = pd.read_csv(OUT / "b5_train.csv")
    feat_cols = [c for c in tr.columns if c not in ("bid", "k", "risk")]
    p = pd.DataFrame({"sid": sc["sid"]})
    p["B1a_small_TC"] = -sc["TC_logv"]
    p["B1b_ncomp"] = sc["WT_ncomp"] + sc["TC_ncomp"] + sc["ET_ncomp"]
    p["B2_shape_mahal"] = L.ShapeDistance().fit(ref[shape_cols]).score(sc[shape_cols])
    gbr = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, random_state=SEED)
    gbr.fit(tr[feat_cols], np.log(tr["risk"] + 0.005))
    p["B5_learned_qc"] = gbr.predict(sc[feat_cols])
    p["B4_rca"] = 1 - sc["rca_best_dice"]
    if "B3_fm_mahal" in sc.columns:
        p["B3_fm_mahal"] = sc["B3_fm_mahal"]
    iec = lambda t, k="iec": sc[[f"{t}_{k}_{r}" for r in ("WT", "TC", "ET")]].mean(1)  # noqa: E731
    p["M1_iec_v10s"] = iec("v10s")
    p["M2_iec_v10r"] = iec("v10r")
    p["M3_iec_v5s"] = iec("v5s")
    p["M4_iec_plus_shape"] = rank01(p["M1_iec_v10s"]) + rank01(p["B2_shape_mahal"])
    p["M5_disp_v10s"] = iec("v10s", "disp")
    return p


def evaluate(df, cols, rng):
    risk = df["risk"].to_numpy()
    n = len(df)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    res = {"n": n, "mean_risk": float(risk.mean()), "median_risk": float(np.median(risk)),
           "n_major": int((risk > MAJOR).sum()), "oracle_aurc": aurc(risk, risk), "random_aurc": float(risk.mean()), "scores": {}}
    boots = {}
    for c in cols:
        pr = df[c].to_numpy()
        a = aurc(risk, pr)
        b = np.array([aurc(risk[i], pr[i]) for i in idx])
        boots[c] = b
        auc = roc_auc_score(risk > MAJOR, pr) if 0 < (risk > MAJOR).sum() < n else None
        res["scores"][c] = {"aurc": a, "aurc_ci95": [float(np.quantile(b, .025)), float(np.quantile(b, .975))],
                            "spearman": float(spearmanr(pr, risk).statistic), "auroc_major": auc}
    return res, boots


def conformal(dev, other, score_col):
    """90% interval for corrected TC log-volume around the auto log-volume."""
    def lr(d):
        return np.log((d["vol_ref_TC"] + 1) / (d["vol_pred_TC"] + 1)).to_numpy()
    q = lambda s, a=0.9: np.quantile(s, min(1, np.ceil((len(s) + 1) * a) / len(s)))  # noqa: E731
    out = {}
    s_dev = np.abs(lr(dev))
    w_const = q(s_dev)
    e = np.abs(lr(other))
    out["constant"] = {"coverage": float((e <= w_const).mean()), "median_halfwidth_ln": float(w_const)}
    allr = rank01(np.r_[dev[score_col].to_numpy(), other[score_col].to_numpy()])
    sc_dev, sc_o = 0.1 + allr[: len(dev)], 0.1 + allr[len(dev):]
    qn = q(s_dev / sc_dev)
    hw = qn * sc_o
    out["score_scaled"] = {"coverage": float((e <= hw).mean()), "median_halfwidth_ln": float(np.median(hw))}
    return out


def main():
    mode = sys.argv[1]
    rng = np.random.default_rng(SEED)
    split = json.loads((OUT / "split.json").read_text())["split"]
    sc = pd.read_csv(OUT / "scores_upenn.csv")
    sc["pid"] = sc["sid"].str.split("_").str[0]
    sc["split"] = sc["pid"].map(split)
    preds = all_scores(sc)
    preds["split"] = sc["split"].values
    dev_sids = preds.loc[preds.split == "dev", "sid"].tolist()
    tcache = OUT / "truth_dev.csv"
    if not tcache.exists():
        get_truth(dev_sids).to_csv(tcache, index=False)
    dev = preds[preds.split == "dev"].merge(pd.read_csv(tcache), on="sid")
    cols = [c for c in preds.columns if c[:1] in "BM" and c != "split"]
    if mode == "dev":
        res, _ = evaluate(dev, cols, rng)
        res["conformal_dev_selfcheck"] = {c: conformal(dev, dev, c) for c in ("M1_iec_v10s", "B2_shape_mahal")}
        res["label"] = "DEV ONLY (75 scans). Test truth unread."
        (OUT / "dev_result.json").write_text(json.dumps(res, indent=1))
        for c, v in sorted(res["scores"].items(), key=lambda kv: kv[1]["aurc"]):
            print(f"{c:22s} AURC {v['aurc']:.4f}  rho {v['spearman']:+.3f}  AUROC {v['auroc_major']}")
        print("oracle", res["oracle_aurc"], "random", res["random_aurc"], "n_major", res["n_major"])
        return
    lock = json.loads((OUT / "lock.json").read_text())
    test_sids = preds.loc[preds.split == "test", "sid"].tolist()
    tt = OUT / "truth_test.csv"
    if not tt.exists():
        get_truth(test_sids).to_csv(tt, index=False)
    test = preds[preds.split == "test"].merge(pd.read_csv(tt), on="sid")
    m = lock["method"]
    base = [c for c in cols if c.startswith("B")]
    res, boots = evaluate(test, [m] + base, rng)
    best = min(base, key=lambda c: res["scores"][c]["aurc"])
    d = boots[m] - boots[best]
    res["primary"] = {"method": m, "best_baseline_on_test": best,
                      "aurc_diff": res["scores"][m]["aurc"] - res["scores"][best]["aurc"],
                      "diff_ci95": [float(np.quantile(d, .025)), float(np.quantile(d, .975))]}
    res["primary"]["PASS"] = bool(all(res["scores"][m]["aurc"] < res["scores"][b]["aurc"] for b in base)
                                  and res["primary"]["diff_ci95"][1] < 0)
    res["secondary_conformal"] = {c: conformal(dev, test, c) for c in (m, best)}
    res["lock"] = lock
    (OUT / "test_result.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res["primary"], indent=1))


if __name__ == "__main__":
    main()
