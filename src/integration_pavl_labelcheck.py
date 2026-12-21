"""Choose the PAVL signal model on LABEL error only (no survival, simulated or real). Development data: TCGA-LGG labels.
60 random sets of 100 checked patients; the score is computed on the other 321. lam = weight of unchecked patients.
Writes output/integration_pavl_labelcheck_2026-12-21.json."""
import json
from concurrent.futures import ProcessPoolExecutor

import integration_pavl_gate as G
import integration_pavl as M
import integration_qba_learn as L
import numpy as np

LAMS = (0.0, 0.1, 1.0)


def job(seeds):
    x, w, S, p, q = G.records().T
    p, rows = np.minimum(p, 0.99), []
    gx, _, gS, gp, gq = G.records("TCGA-GBM").T
    al = np.ones(len(gx), bool)
    ap = M.emission(gS, np.minimum(gp, 0.99), gq, al, gx, want=True)
    am = M.mixture(gS, al, gx, want=True)
    for s in seeds:
        val = np.zeros(len(x), bool)
        val[np.random.default_rng(s).choice(len(x), 100, replace=False)] = True
        u, r = ~val, {}
        for lam in LAMS:
            for name, f in ((f"purity_lam{lam}", M.emission(S, p, q, val, x, lam=lam)), (f"nopurity_lam{lam}", M.mixture(S, val, x, lam=lam)),
                            (f"purity_GBMarray_lam{lam}", M.emission(S, p, q, val, x, lam=lam, array=ap)),
                            (f"nopurity_GBMarray_lam{lam}", M.mixture(S, val, x, lam=lam, array=am))):
                o = f[2] * f[0] / (f[2] * f[0] + (1 - f[2]) * f[1])
                o = np.clip(o, 1e-4, 1 - 1e-4)[u]
                r[name] = [np.mean((o - x[u]) ** 2), -np.mean(np.where(x[u] == 1, np.log(o), np.log(1 - o))), o.mean() - x[u].mean()]
        r["gistic_call"] = [np.mean((w[u] - x[u]) ** 2), np.nan, w[u].mean() - x[u].mean()]
        rows.append(r)
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as ex:
        rows = [r for c in ex.map(job, np.array_split(np.arange(8_000_000, 8_000_060), 6)) for r in c]
    out = {k: dict(zip(("brier", "log_loss", "prevalence_bias"), np.round(np.mean([r[k] for r in rows], 0), 4).tolist())) for k in rows[0]}
    (L.OUTPUT / "integration_pavl_labelcheck_2026-12-21.json").write_text(json.dumps(out, indent=1))
    for k in sorted(out, key=lambda k: out[k]["brier"]):
        print(f"{k:26s}", out[k])
    g = G.records("TCGA-GBM")
    print("GBM records", len(g), "losses", int(g[:, 0].sum()), "array fit", np.round(M.emission(g[:, 2], np.minimum(g[:, 3], .99), g[:, 4], np.ones(len(g), bool), g[:, 0], want=True), 2))
