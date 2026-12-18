"""Apply the v3 design to REAL TCGA-GBM PFI (CDKN2A ASCAT3 label). EXPLORATORY application, not a test:
the true effect is unknown and Track C already opened this outcome. Settings locked in
paper/integration_tcga_v3_lock_2026-12-18.md before this script was run.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

import integration_qba_learn as L
import trackC_cdkn2a_analysis as A
import trackC_cdkn2a_cohort as K
import trackC_cdkn2a_common as C
from integration_qba_core import cox_fit
from integration_qba_correct import BiasParams, _Problem
from integration_qba_sim import BASE

GRID = [(0.97, 0.97, 0.10), (0.97, 0.97, 0.25), (0.93, 0.93, 0.10), (0.93, 0.93, 0.25),
        (0.90, 0.85, 0.10), (0.90, 0.85, 0.25)]


def main():
    out = L.OUTPUT / "integration_tcga_v3_2026-12-18.json"
    if out.exists():
        raise SystemExit("already run")
    df = A.load_real_frame(C.check_lock())
    d = df[K.main_cohort_mask(df)]
    d = A.endpoint_frame(d, "PFI", None)
    d = d[d[["age", "mgmt", "kps80"]].notna().all(axis=1)].reset_index(drop=True)
    t = d["time"].to_numpy(float) / 7.0  # days -> weeks (simulator units)
    e = d["event"].to_numpy(bool)
    x = d["lab_ascat3"].to_numpy(float)
    age = (d["age"].to_numpy(float) - d["age"].mean()) / d["age"].std()
    mg, kps = d["mgmt"].to_numpy(float), d["kps80"].to_numpy(float)
    z = np.column_stack([age, mg, kps])
    nv = cox_fit(t, e, np.column_stack([x, z]))
    des = json.loads((L.OUTPUT / "integration_learn_design.json").read_text())
    rows = []
    for se, sp, pfp in GRID:
        bias = BiasParams(se=se, sp=sp, p_fp=pfp, onset_shares=BASE.onset_shares)
        prob = _Problem(t, e, x, z, mg, bias, 6)
        st = prob.start()
        thc, _ = L.fit_penalised(prob, st, "logF", 2.0)
        curve = L.profile_curve(prob, thc if abs(thc[0]) < 3 else st)
        fl = L.fine_curves(np.r_[np.zeros(5), curve][None, None, :])
        b = float(L.point(fl, *des["point"])[0])
        lo, hi = (float(v[0]) for v in L.interval(fl, *des["interval"]))
        rows.append({"se": se, "sp": sp, "p_fp": pfp, "hr": np.exp(b), "lo": np.exp(lo), "hi": np.exp(hi)})
    res = {"label": "REAL TCGA-GBM PFI, exploratory application of v3; outcome already opened by Track C",
           "n": int(len(t)), "events": int(e.sum()),
           "naive_hr": float(np.exp(nv.beta[0])),
           "naive_ci": [float(np.exp(nv.beta[0] - 1.96 * nv.se[0])), float(np.exp(nv.beta[0] + 1.96 * nv.se[0]))],
           "v3_by_assumed_error": rows}
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
