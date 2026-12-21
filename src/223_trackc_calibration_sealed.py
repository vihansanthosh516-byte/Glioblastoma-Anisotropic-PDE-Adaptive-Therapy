#!/usr/bin/env python3
"""Script 223: sealed replication of the 8 calibrated mixture_drift_q worlds.
Lock: paper/trackc_calibration_sealed_lock_2026-12-20.md. SIMULATION ONLY. Run once.
Writes output/trackc_calibration_sealed_2026-12-20/results.json and worlds.csv."""
import csv
import importlib.util
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
SRC = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC))
import trackc_calibration as cal  # noqa: E402

PROJECT_ROOT = SRC.parent
OUT = PROJECT_ROOT / "output" / "trackc_calibration_sealed_2026-12-20"
WORLDS = (119, 217, 306, 307, 359, 366, 448, 471)
N_PAT = 3000
SEALED = {"d_seed": 20262490, "noise_d": 2_390_000, "k_seed": 20262491, "noise_k": 2_390_100}


def _load(name, filename):
    spec = importlib.util.spec_from_file_location(name, SRC / filename)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def job(w):
    d_mod = _load("tc193", "193_trackc_negative_controls.py")
    k_mod = _load("tc201", "201_trackc_stratified_anchor.py")
    cfg = dict(cal.get_config("mixture_drift_q"), **SEALED)
    keys = cal.world_keys(cfg["family"])
    a = d_mod.evaluate_world(w, N_PAT, cfg, keys)
    b = k_mod.evaluate_world(w, N_PAT, cfg)
    row = dict(a)
    row.update({k: v for k, v in b.items() if k not in row})
    row["passes"] = bool(a["controlled"] and b["all_ok"])
    return row


def main():
    if OUT.exists():
        raise SystemExit("already used")
    d_mod = _load("tc193", "193_trackc_negative_controls.py")
    kept = d_mod.read_kept(cal.stage_dir("C", cal.get_config("mixture_drift_q")))
    ws = [w for w in kept if int(w["world"]) in WORLDS]
    if len(ws) != len(WORLDS):
        raise SystemExit(f"expected {len(WORLDS)} worlds, found {len(ws)}")
    with ProcessPoolExecutor(max_workers=4) as ex:
        rows = list(ex.map(job, ws))
    n_pass = sum(r["passes"] for r in rows)
    verdict = "REPLICATES" if n_pass >= 5 else ("PARTIAL" if n_pass >= 3 else "FAILS")
    OUT.mkdir(parents=True)
    with (OUT / "worlds.csv").open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    res = {"lock": "paper/trackc_calibration_sealed_lock_2026-12-20.md", "label": "SIMULATION; sealed seeds",
           "seeds": SEALED, "n_patients": N_PAT, "worlds": list(WORLDS), "n_pass": n_pass, "verdict": verdict,
           "per_world": {int(r["world"]): {k: r[k] for k in ("passes", "re_pass", "dd2_ok", "lm_ok", "unmeth_ok",
                                                         "meth_ok", "q_ok", "re_median_interp", "dd2_hr", "lm_hr",
                                                         "median_non_responders", "median_responders")}
                         for r in rows}}
    (OUT / "results.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({"verdict": verdict, "n_pass": n_pass}, indent=1))
    for r in rows:
        print(r["world"], r["passes"], r["re_pass"], r["dd2_ok"], r["lm_ok"], r["unmeth_ok"], r["meth_ok"],
              round(r["lm_hr"], 3), round(r["median_non_responders"], 1))


if __name__ == "__main__":
    main()
