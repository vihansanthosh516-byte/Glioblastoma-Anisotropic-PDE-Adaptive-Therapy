"""Track B QC: outcome-blind dev/test split + power simulation (SIMULATION ONLY).

Split: sha256("trackB-qc-2026-12-11|" + patient_id); first hex digit 0-7 -> dev, 8-f -> test.
Uses only the file list of manual masks (patient IDs), never mask contents.

Power: Gaussian-copula simulation of a test set of size n_test. Truth risk is heavy-tailed
(most scans barely corrected). Baseline and method scores have rank correlation rho_b and
rho_m with the truth. Primary score: AURC (risk = truth, rank by predicted risk). Pass if the
95% paired-bootstrap CI of AURC_method - AURC_baseline is below 0.

Run: .venv/Scripts/python.exe -W ignore src/trackB_qc_split_power.py <manual_ids.txt>
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
OUT = PROJECT_ROOT / "output" / "trackB_qc"
SALT = "trackB-qc-2026-12-11|"


def split_of(pid: str) -> str:
    h = hashlib.sha256((SALT + pid).encode()).hexdigest()
    return "dev" if h[0] in "01234567" else "test"


def aurc(risk: np.ndarray, pred: np.ndarray) -> float:
    """Area under risk-coverage curve. Keep lowest predicted risk first."""
    order = np.argsort(pred, kind="stable")
    r = risk[order]
    cum = np.cumsum(r) / np.arange(1, len(r) + 1)
    return float(cum.mean())


def sim_power(n, rho_b, rho_m, rho_e=0.5, n_sim=300, n_boot=1000, seed=0):
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_sim):
        z = rng.standard_normal(n)
        e = rng.multivariate_normal([0, 0], [[1, rho_e], [rho_e, 1]], size=n)
        zb = rho_b * z + np.sqrt(1 - rho_b**2) * e[:, 0]
        zm = rho_m * z + np.sqrt(1 - rho_m**2) * e[:, 1]
        risk = np.exp(-4.0 + 1.2 * z)  # heavy-tailed: median ~0.018, few large
        risk = np.minimum(risk, 1.0)
        idx = rng.integers(0, n, size=(n_boot, n))
        d = np.array([aurc(risk[i], zm[i]) - aurc(risk[i], zb[i]) for i in idx])
        if np.quantile(d, 0.975) < 0:
            hits += 1
    return hits / n_sim


def main():
    ids_file = Path(sys.argv[1])
    pids = sorted({l.strip().split("_")[0] for l in ids_file.read_text().splitlines() if l.strip()})
    split = {p: split_of(p) for p in pids}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "split.json").write_text(json.dumps({"salt": SALT, "rule": "sha256 first hex 0-7 dev", "split": split}, indent=1))
    n_dev = sum(v == "dev" for v in split.values())
    n_test = len(split) - n_dev
    res = {"label": "SIMULATION ONLY (no outcome data used)", "n_dev": n_dev, "n_test": n_test, "grid": []}
    for rho_b in (0.3, 0.5):
        for gain in (0.1, 0.2, 0.3):
            p = sim_power(n_test, rho_b, min(rho_b + gain, 0.95), seed=int(100 * rho_b + 10 * gain))
            res["grid"].append({"rho_baseline": rho_b, "rho_method": round(rho_b + gain, 2), "power": p})
            print(rho_b, gain, p, flush=True)
    (OUT / "power_sim.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
