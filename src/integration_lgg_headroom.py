"""How much can any label correction gain in TCGA-LGG at the MEASURED GISTIC error? SIMULATED outcomes only.
Not the gate and not a test. Error rates: output/integration_lgg_labels_2026-12-21.json (Se 0.844, Sp 0.979).
Distance = |log HR - reference log HR from the true label in the same patients|.
  *_val    Se/Sp estimated from a random 100-patient validation subset (as in the test rules)
  *_known  the true Se/Sp are given (a ceiling: real use never has this)
  logF22_x also uses the true label of the 100 validated patients inside the likelihood (known idea, exploratory)
Writes output/integration_lgg_headroom_2026-12-21.json.
"""
import json
from concurrent.futures import ProcessPoolExecutor

import integration_real_test_power as P  # sets single-thread BLAS before numpy loads
import numpy as np

import integration_qba_harness as H
import integration_qba_learn as L
from integration_qba_core import cox_fit
from integration_qba_correct import _Problem
from integration_qba_rivals import mcsimex

CELL = dict(n=421, prev=0.107, ev=0.245, se=0.844, sp=0.979)
BETAS, REPS, CHUNKS, SEED = (0.5, 1.0, 1.5), 240, 8, 7_500_000_000
NAMES = ["naive", "mcsimex_val", "mcsimex_known", "logF22_val", "logF22_known", "logF22_x"]


def logf(d, se, sp, val=None):
    prob = _Problem(d.time, d.event, d.x_obs, d.z, d.mgmt, H.bias_for(se, sp, 0.0), 6)
    if val is not None:  # validated patients: the label is known
        for x in (0, 1):
            prob.log_m[x] = np.where(val, np.where(d.x_true == x, 0.0, -50.0), prob.log_m[x])
    return L.fit_penalised(prob, prob.start(), "logF", 2.0)[0][0]


def job(a):
    beta, seed = a
    rng = np.random.default_rng(seed)
    out = np.full((REPS // CHUNKS, len(NAMES)), np.nan)
    for r in range(len(out)):
        d = P.draw(rng, CELL, beta)
        ref = cox_fit(d.time, d.event, np.column_stack([d.x_true, d.z])).beta[0]
        val = np.zeros(CELL["n"], bool)
        val[rng.choice(CELL["n"], P.N_VAL, replace=False)] = True
        se, sp = P.se_sp(d, val)
        nv = cox_fit(d.time, d.event, np.column_stack([d.x_obs, d.z])).beta[0]
        e = [nv, mcsimex(d, se, sp, rng)[0], mcsimex(d, CELL["se"], CELL["sp"], rng)[0], logf(d, se, sp),
             logf(d, CELL["se"], CELL["sp"]), logf(d, se, sp, val)]
        out[r] = np.abs(np.clip(e, -5, 5) - ref)
    return out


if __name__ == "__main__":
    jobs = [(b, SEED + 100 * i + j) for i, b in enumerate(BETAS) for j in range(CHUNKS)]
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(job, jobs))
    rows = []
    for i, b in enumerate(BETAS):
        D = np.concatenate(res[i * CHUNKS:(i + 1) * CHUNKS])
        rows.append({"beta": b, "failed": int(np.isnan(D).any(1).sum()),
                     "mean_distance": dict(zip(NAMES, np.round(np.nanmean(D, 0), 3).tolist())),
                     "p_closer_than_naive": dict(zip(NAMES, np.round(np.nanmean(D < D[:, :1], 0), 3).tolist()))})
        print(rows[-1])
    (L.OUTPUT / "integration_lgg_headroom_2026-12-21.json").write_text(
        json.dumps({"simulated_outcomes": True, "cell": CELL, "reps": REPS, "seed": SEED, "rows": rows}, indent=1))
