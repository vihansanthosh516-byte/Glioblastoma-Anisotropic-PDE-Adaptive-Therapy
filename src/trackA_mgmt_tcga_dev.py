"""Track A MGMT: TCGA-GBM development check (role: development, see output/trackA_mgmt_lists.json).

Runs the Track C C2 baselines B1-B5 and mixture variants M1/M2 (src/trackC_mgmt_rna.py fit_predict) on
TCGA STAR TPM with MGMT-STP27 array labels. Repeated 5x10 CV, same seed. Writes output/trackA_mgmt_tcga_dev.json.
"""
from concurrent.futures import ThreadPoolExecutor
import io
import json
from pathlib import Path
import urllib.request

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold

import trackC_mgmt_rna as c2
from sklearn.linear_model import LogisticRegressionCV as _LRCV


def _lrcv(**kw):
    # Newer scikit-learn drops the `penalty` argument; l1_ratios=[0.5] already gives the same elastic net.
    kw.pop("penalty", None)
    return _LRCV(**kw)


c2.LogisticRegressionCV = _lrcv

ROOT = Path(__file__).resolve().parents[1]
CACHE = Path("/tmp/trackA_mgmt_tcga_rna")
OUT = ROOT / "output/trackA_mgmt_tcga_dev.json"
GDC = "https://api.gdc.cancer.gov/data/"


def fetch(uuid):
    p = CACHE / (uuid + ".tsv")
    for attempt in range(6):
        if p.exists():
            break
        try:
            with urllib.request.urlopen(GDC + uuid, timeout=300) as r:
                data = r.read()
            p.write_bytes(data)
        except OSError:
            import time; time.sleep(2 ** attempt)
    t = pd.read_csv(p, sep="\t", comment="#")
    t = t[t["gene_id"].str.startswith("ENSG")]
    return t.groupby("gene_name")["tpm_unstranded"].sum()


def main():
    rows = json.loads((ROOT / "output/trackA_mgmt_lists.json").read_text())["cohorts"]["tcga_gbm"]["rows"]
    CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as ex:
        cols = list(ex.map(lambda r: fetch(r["rna_uuid"]), rows))
    expr = pd.concat(cols, axis=1); expr.columns = [r["case"] for r in rows]
    y = np.array([r["label"] for r in rows])
    f = c2.features(expr)
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=c2.SEED)
    aucs = {m: [] for m in c2.METHODS}
    for tr, te in cv.split(f, y):
        for m in c2.METHODS:
            s = c2.fit_predict(m, f.iloc[tr], y[tr], f.iloc[te], expr.iloc[:, tr], expr.iloc[:, te])
            aucs[m].append(roc_auc_score(y[te], s))
    res = {m: {"mean_auc": float(np.mean(v)), "sd_auc": float(np.std(v))} for m, v in aucs.items()}
    bb = max((m for m in res if m.startswith("B")), key=lambda m: res[m]["mean_auc"])
    bm = max((m for m in res if m.startswith("M")), key=lambda m: res[m]["mean_auc"])
    out = {"cohort": "TCGA-GBM, IDH hotspot excluded, STP27 array labels, STAR TPM", "n": int(len(y)),
           "n_methylated": int(y.sum()), "cv": "5x10 repeated stratified, seed %d" % c2.SEED, "results": res,
           "best_baseline": bb, "best_method_variant": bm,
           "delta": res[bm]["mean_auc"] - res[bb]["mean_auc"], "go_rule": "delta >= 0.05 (Track C gate)",
           "note": "development only; M1/M2 selection on dev; TPM differs from CGGA RSEM units"}
    out["go"] = bool(out["delta"] >= 0.05)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
