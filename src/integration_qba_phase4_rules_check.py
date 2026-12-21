"""Read-only check of fix-plan 4.3 options (a) and (b) on saved Phase 4 DESIGN rows. Not a test; prints only."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import integration_qba_harness as H, integration_qba_phase4 as P
arr = np.load(ROOT / "output" / "integration_phase4_rows.npz")["arr"]
C, R = arr.shape[:2]; beta = np.array([c[0] for c in P.CELLS]); one = arr[:, :, :22]
s, p = arr[:, :, -2].ravel(), arr[:, :, -1].ravel()
E = {k: f(one, s, p) for k, f in H.REGISTRY.items()}
rm = lambda e: H.rmse_by_cell(e, beta, R)
n = rm(E["naive"]); nv = E["naive"]
def show(k, e):
    r = rm(e); q = r / n
    print(f"{k:28s} mean {r.mean():.4f} worst/naive {q.max():.3f} cells>1.05: {(q>1.05).sum()}")
print("shape", arr.shape)
for k in E: show(k, E[k])
print("oracle best-per-cell mean", np.min([rm(e) for e in E.values()], axis=0).mean().round(4))
print("-- switch: naive if |naive|<c else rival (IN-SAMPLE, optimistic)")
for k in ("mcsimex", "logF22", "rc", "mle", "v10_blend"):
    res = []
    for c in np.arange(0, 1.01, .05):
        r = rm(np.where(np.abs(nv) < c, nv, E[k])); res.append((r.mean(), (r/n).max(), c))
    ok = [x for x in res if x[1] <= 1.05]
    print(k, "best mean (mean,worst,c)", np.round(min(res), 3), "| best with worst<=1.05", np.round(min(ok), 3) if ok else None)
# bootstrap: best switch vs mcsimex mean RMSE
rng = np.random.default_rng(1); bb = beta[:, None]
G = {k: e.reshape(C, R) for k, e in E.items()}
for c in (.2, .3, .4):
    sw = np.where(np.abs(G["naive"]) < c, G["naive"], G["mcsimex"]); d = []
    for _ in range(2000):
        i = rng.integers(0, R, (C, R)); f = lambda g: np.sqrt(np.nanmean(np.take_along_axis((g - bb) ** 2, i, 1), 1)).mean()
        d.append(f(sw) - f(G["mcsimex"]))
    print("switch c", c, "minus mcsimex mean RMSE 95% boot", np.round(np.percentile(d, [2.5, 50, 97.5]), 4))
