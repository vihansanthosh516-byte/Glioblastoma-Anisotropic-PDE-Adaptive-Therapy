"""Phase 3 'done when' check: 3 known cases on DESIGN seeds (not a test). Writes output/integration_gen3_check.json."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_gen3 as G
from integration_qba_core import cox_limit_misclassified
from integration_qba_harness import _curves, correction
from integration_qba_learn import FINE

REPS, SEED = 30, 7_100_000_000  # design-only seed range for Phase 3 checks
CASES = {"a_no_error": G.Cell(0.7, 0.0, 0.0, se=0.999, sp=0.999, cens=0.0),
         "b_null_effect": G.Cell(0.0, 0.0, 0.0, cens=0.0),
         "c_attenuation": G.Cell(0.7, 0.0, 0.0, cens=0.0)}


def job(a):
    name, seed = a
    c, rng = CASES[name], np.random.default_rng(seed)
    v = SimpleNamespace(se_hat=c.se, sp_hat=c.sp)  # true rates for this check only
    return np.array([G.fit_cell_row(G.gen(rng, c, G.load_coefs()), v, c.pfp_assumed, rng) for _ in range(REPS)])


if __name__ == "__main__":
    names = list(CASES)
    with ProcessPoolExecutor(max_workers=3) as ex:
        arrs = list(ex.map(job, [(n, SEED + i) for i, n in enumerate(names)]))
    out = {}
    for n, arr in zip(names, arrs):
        c = CASES[n]
        corr = correction(arr[None])
        fz, ok = _curves(arr[None])
        mle = np.where(ok, FINE[np.argmax(fz, axis=1)], np.nan)
        out[n] = {"naive_mean": float(np.nanmean(arr[:, 0])), "correction_mean": float(np.nanmean(corr)), "mle_mean": float(np.nanmean(mle)),
                  "mcsimex_mean": float(np.nanmean(arr[:, 20])), "psp_naive_mean": float(np.nanmean(arr[:, 22])),
                  "exact_naive_limit": float(cox_limit_misclassified(np.exp(c.beta), 0.5, c.se, c.sp, c.nev / c.n))}
    a, b, cc = out["a_no_error"], out["b_null_effect"], out["c_attenuation"]
    out["checks"] = {
        "a_naive_and_correction_near_0.7": abs(a["naive_mean"] - 0.7) < 0.08 and abs(a["correction_mean"] - 0.7) < 0.08,
        "b_all_near_0": all(abs(b[k]) < 0.08 for k in ("naive_mean", "correction_mean", "mcsimex_mean", "psp_naive_mean")),
        "c_naive_near_exact_limit": abs(cc["naive_mean"] - cc["exact_naive_limit"]) < 0.08,
        "c_correction_closer_to_truth": abs(cc["correction_mean"] - 0.7) < abs(cc["naive_mean"] - 0.7),
        "a_mle_near_0.7": abs(a["mle_mean"] - 0.7) < 0.08, "c_mle_near_0.7": abs(cc["mle_mean"] - 0.7) < 0.08}
    out["reps"], out["seed"] = REPS, SEED
    (G.L.OUTPUT / "integration_gen3_check.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
