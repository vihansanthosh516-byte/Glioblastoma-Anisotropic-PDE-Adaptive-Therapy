"""Fit P(CDKN2A deleted | age, MGMT) on the main TCGA cohort (labels + covariates ONLY; no outcome columns).
Input: output/integration_multi_real_inputs.npz keys x (ASCAT3 label) and z (age std, MGMT, KPS80).
Output: output/integration_gen3_coefs.json, used by src/integration_qba_gen3.py when confound=True."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from integration_qba_gen3 import COEF_FILE
from integration_qba_learn import OUTPUT

r = np.load(OUTPUT / "integration_multi_real_inputs.npz")
x, z = r["x"], r["z"]
ok = np.isfinite(x) & np.isfinite(z[:, :2]).all(axis=1)
X = np.column_stack([np.ones(ok.sum()), z[ok, 0], z[ok, 1]])
y = x[ok]


def nll(b):
    p = np.clip(expit(X @ b), 1e-9, 1 - 1e-9)
    return -np.sum(y * np.log(p) + (1 - y) * np.log(1 - p))


b = minimize(nll, np.zeros(3), method="BFGS").x
out = {"a0": float(b[0]), "a_age": float(b[1]), "a_mgmt": float(b[2]), "n": int(ok.sum()),
       "prevalence": float(y.mean()), "source": "output/integration_multi_real_inputs.npz (x, z[:, :2])"}
COEF_FILE.write_text(json.dumps(out, indent=1))
print(json.dumps(out))
