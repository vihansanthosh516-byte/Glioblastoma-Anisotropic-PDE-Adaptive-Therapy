"""Bias ceiling check (problem map v2, FIX 1). Exact naive Cox limit under label error (no simulation, no data).
For each label quality and true log HR: naive bias, naive RMSE (bias + large-sample variance), and an approximate
RMSE of an unbiased correction (variance inflated by 1/(Se+Sp-1)^2). Ratio < 0.97 means a 3% win is possible."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from integration_qba_core import cox_limit_misclassified

OUT = Path(__file__).resolve().parent.parent / "output" / "integration_bias_ceiling_2026-12-19.json"
LABELS = {"gistic_single": (0.92, 0.83), "absolute_single": (0.95, 0.95), "majority_of_3_approx": (0.98, 0.96),
          "panel_low_purity_assumed": (0.85, 0.90)}
res = {}
for events in (110, 220):
    for name, (se, sp) in LABELS.items():
        for beta in (0.2, 0.4, 0.7):
            pi = 0.5 * se + 0.5 * (1 - sp)
            b = cox_limit_misclassified(math.exp(beta), 0.5, se, sp, 0.75)  # returns log HR
            v = 1 / (events * pi * (1 - pi))
            rn = math.sqrt((b - beta) ** 2 + v)
            rc = math.sqrt(v) / (se + sp - 1)
            res[f"{name}|beta{beta}|ev{events}"] = {"naive_limit": round(b, 4), "bias": round(b - beta, 4),
                                                    "naive_rmse": round(rn, 4), "unbiased_corr_rmse": round(rc, 4),
                                                    "ratio_corr_to_naive": round(rc / rn, 3)}
OUT.write_text(json.dumps({"note": "approximate large-sample ceiling; corr RMSE is a rough model", "rows": res}, indent=1))
for k, r in res.items():
    print(k, r["bias"], r["naive_rmse"], r["unbiased_corr_rmse"], r["ratio_corr_to_naive"])
