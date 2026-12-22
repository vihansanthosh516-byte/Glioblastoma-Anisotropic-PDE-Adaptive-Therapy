"""Post hoc look at the reference answers of the one-time LGG test. No correction method is run here."""
import json
from pathlib import Path

import numpy as np

import integration_real_test as T

OUT = Path(__file__).resolve().parent.parent / "output" / "integration_real_test_posthoc_2026-12-22.json"

d, dr, _ = T.join(T.labels(), json.loads(T.CLIN.read_text()))
a, b = np.asarray(d.x_true), np.asarray(dr.x_true)
rng = np.random.default_rng(1)
R = []
for _ in range(500):
    i = rng.integers(0, len(a), len(a))
    x, y = T.take(d, i), T.take(dr, i)
    R.append((T.M.cox1(x, x.x_true), T.M.cox1(y, y.x_true)))
q = np.percentile(np.array(R, float), [2.5, 97.5], axis=0).T.tolist()
main_only, raw_only = (a == 1) & (b == 0), (a == 0) & (b == 1)
res = {"post_hoc": True, "n": len(a), "main_only": int(main_only.sum()), "raw_only": int(raw_only.sum()),
       "deaths_main_only": int(d.event[main_only].sum()), "deaths_raw_only": int(d.event[raw_only].sum()),
       "reference_logHR": float(T.M.cox1(d, d.x_true)), "boot95": q[0],
       "reference_logHR_raw_rule": float(T.M.cox1(dr, dr.x_true)), "boot95_raw_rule": q[1]}
OUT.write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
