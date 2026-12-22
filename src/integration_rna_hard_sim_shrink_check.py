"""Post hoc check, SIMULATED survival, new seeds: is the gain of `adapt` only shrinkage? Every method is multiplied by its own best factor."""
import json
from concurrent.futures import ProcessPoolExecutor

import integration_rna_survival_hard as H
import numpy as np

M = ("rc_cut", "latent_cut", "soft_z", "em_transport", "em_transport_z", "em_transport_r", "adapt")


def job(a):
    H.METHODS = M
    return H.job(a)


if __name__ == "__main__":
    H.load()
    J = [(8_830_000_000 + 1000 * k, n, b, s, 25) for k, (n, b, s) in enumerate((n, b, s) for n in H.NS for b in H.BETAS for s in H.SCEN)]
    with ProcessPoolExecutor(2) as ex:
        R = [np.column_stack([np.array([r[0] for r in w], float), [r[1] for r in w]]) for *_, w in ex.map(job, J)]
    A, F = np.array(R), np.arange(.5, 1.21, .05)  # cells x worlds x (methods, reference)
    out = {"post_hoc": True, "simulated_survival": True, "worlds_per_cell": 25, "methods": {}}
    for i, m in enumerate(M):
        e = [float(np.abs(f * A[..., i] - A[..., -1]).mean()) for f in F]
        out["methods"][m] = {"as_is": float(np.abs(A[..., i] - A[..., -1]).mean()), "best_factor": round(float(F[np.argmin(e)]), 2), "with_best_factor": min(e)}
    best = min(v["with_best_factor"] for k, v in out["methods"].items() if k != "adapt")
    out["gain_adapt_as_is_vs_best_shrunk_rival"] = 1 - out["methods"]["adapt"]["as_is"] / best
    out["gain_both_with_best_factor"] = 1 - out["methods"]["adapt"]["with_best_factor"] / best
    (H.ROOT / "output" / "integration_rna_hard_sim_shrink_check_2026-12-22.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
