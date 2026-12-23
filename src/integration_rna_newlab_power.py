"""Practice, SIMULATED survival: if one new lab is ONE fixed set of patients, how often does each method win? Uses TCGA patients only.
48 pretend labs: 110 patients from the half not used as source, one random lab change each, 3 effects x 10 survival draws."""
import json
import time
from concurrent.futures import ProcessPoolExecutor

import integration_rna_newlab_test as T
import integration_rna_rivals as R
import numpy as np
from integration_rna_headroom import flex

H = R.H
EXTRA = {"tail30": dict(tail=.3), "learned_cal": dict(learn=True, temper="cal")}
NAMES = T.SIMPLE + ("flex", "blend", "flex+em", "flex+avg_simple", "tail30", "tail30+emz", "learned_cal")


def lab(seed):
    rng, (u, y, z, gbm) = np.random.default_rng(seed), H.load()
    i = rng.permutation(len(u))
    src, tgt = i[::2], i[1::2]
    share, up = rng.uniform(.2, .9), np.exp(rng.uniform(-.7, .7))
    p = np.where(gbm[tgt], share / gbm[tgt].mean(), (1 - share) / (1 - gbm[tgt].mean())) * np.where(y[tgt], up, 1.)
    j = rng.choice(tgt, 110, replace=False, p=p / p.sum())
    v = rng.uniform(-2, 2) + rng.uniform(.75, 1.25) * u[j] + rng.uniform(0, .7) * rng.standard_normal(110)
    us, ys, zs, Z, out = u[src], y[src], z[src], z[j], []
    x, zz, c = np.r_[ys, y[j]] * 1., np.vstack([zs, Z]), np.r_[np.zeros(len(src)), np.ones(110)]
    for beta in (.3, .8, 1.3):
        for _ in range(10):
            eta = beta * x + zz @ np.array([.35, .5, .8, 1.2]) + .4 * rng.standard_normal(len(x)) + .3 * rng.standard_normal() * c
            life, cens = (rng.exponential(1, len(x)) / np.exp(eta - 1.2)) ** (1 / 1.3), rng.uniform(.3, 5, len(x))
            d = dict(t=np.minimum(life, cens), e=(life <= cens) * 1., x=x, z=zz, v=np.r_[us, v], c=c)
            q, ref = R.estimates(d, False)
            q = dict(zip(R.PY, q))
            P = R.Pool(d, *R.strata(d))
            q["avg_simple"] = (q["em_pool"] + q["em_pool_z"]) / 2
            q["flex"] = flex(P, us, ys, zs, v, Z)
            for m, a in EXTRA.items():
                q[m] = flex(P, us, ys, zs, v, Z, **a)
            q["blend"], q["flex+em"], q["flex+avg_simple"], q["tail30+emz"] = [(q[a] + q[b]) / 2 for a, b in (("flex", "em_pool_z"), ("flex", "em_pool"), ("flex", "avg_simple"), ("tail30", "em_pool_z"))]
            out.append([abs(q[m] - ref) for m in NAMES])
    return np.mean(out, 0)


if __name__ == "__main__":
    t0 = time.time()
    with ProcessPoolExecutor(4) as ex:
        A = np.array(list(ex.map(lab, range(8_930_000_000, 8_930_000_048))))
    print("seconds", round(time.time() - t0))
    k = len(T.SIMPLE)
    rng, out = np.random.default_rng(1), {}
    pairs = np.array([rng.choice(48, 2, replace=False) for _ in range(4000)])
    for j, m in enumerate(NAMES):
        two = A[pairs].mean(1)
        out[m] = {"mean_error": A[:, j].mean(), "one_lab_beats_every_simple": np.mean(A[:, j] < A[:, :k].min(1)), "two_labs_beat_every_simple": np.mean(two[:, j] < two[:, :k].min(1)), "beats_em_pool_z_one_lab": np.mean(A[:, j] < A[:, 4])}
        print(f"{m:<17}", {a: round(float(b), 3) for a, b in out[m].items()})
    (H.ROOT / "output" / "integration_rna_newlab_power_2026-12-22.json").write_text(json.dumps({"simulated_survival": True, "practice_only": True, "methods": out}, indent=1, default=float))
