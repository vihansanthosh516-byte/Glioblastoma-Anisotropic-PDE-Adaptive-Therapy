"""Phase 4 add-on: Wald coverage of rivals that report a variance (design seeds only)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_harness as H
import integration_qba_learn as L
from integration_qba_phase4 import CELLS

arr = np.load(L.OUTPUT / "integration_phase4_rows.npz")["arr"]
C, R = arr.shape[:2]
bb = np.repeat([c[0] for c in CELLS], R)
out = {}
for k, (b, v) in {"mcsimex_wald": (20, 21), "rc_wald": (3, 4), "logF22_wald": (1, 2)}.items():
    e, s = arr[:, :, b].ravel(), np.sqrt(np.abs(arr[:, :, v].ravel()))
    cov = H.coverage(e - H.Z * s, e + H.Z * s, bb).reshape(C, R).mean(axis=1)
    out[k] = {"cover_mean": float(cov.mean()), "cover_min": float(cov.min()), "cover_by_cell": np.round(cov, 3).tolist(),
              "width_median": float(np.nanmedian(2 * H.Z * s))}
d = json.loads((L.OUTPUT / "integration_phase4_design.json").read_text())
for k in ("mle_LR_plugin", "mle_LR_pba"):
    cb = d["intervals"][k]["cover_by_cell"]
    out[k] = {"cover_mean": d["intervals"][k]["cover_mean"], "cover_min": min(cb), "cover_by_cell": cb,
              "width_median": d["intervals"][k]["width_median"]}
(L.OUTPUT / "integration_phase4_cover.json").write_text(json.dumps(out, indent=1))
for k, v in out.items():
    print(f"{k:14s} mean {v['cover_mean']:.3f} min {v['cover_min']:.3f} width {v['width_median']:.3f}  {v['cover_by_cell']}")
