"""Script 225: real Track C controllers on the calibrated mixture_drift_q worlds (SIMULATION, dev seeds).

Plan: paper/trackc_controller_test_plan_2026-12-20.md.
Worlds come from output/trackc_stage2_C_calibration_mixture_drift_q/worlds.csv (script 192).
Each world gets selection / calibration / evaluation cohorts from trackc_calibration.draw_patients,
signals from generate_integrated_signals, and run_shared_policy_world (script 211) with the
finite-set controllers and the matched no-signal control.

Usage:
  python src/225_trackc_controller_calibrated.py --timing          1 world, 4 patients per cohort, outcomes discarded
  python src/225_trackc_controller_calibrated.py --n N --workers K  the 7 primary worlds
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import io
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parent
ROOT = SRC.parent
sys.path.insert(0, str(SRC))

import trackc_calibration as calibration  # noqa: E402
import trackc_seed_registry as registry  # noqa: E402
from trackc_integrated_signal_model import F0_REFERENCE_BOUNDS, SignalModelParameters, generate_integrated_signals  # noqa: E402

WORLDS_CSV = ROOT / "output" / "trackc_stage2_C_calibration_mixture_drift_q" / "worlds.csv"
OUT_DIR = ROOT / "output" / "trackc_controller_calibrated_2026-12-20"
PRIMARY_WORLDS = (119, 217, 306, 307, 366, 448, 471)
SIGNAL = SignalModelParameters(q=0.7, a=0.75, b=0.75, d=0.75)
# Dev seeds (registry stage2_dev block). Each is a base; streams are [base, world, k].
SEED_TIMING = 20262094
SEED_SCEN = {"selection": 20262096, "calibration": 20262097, "evaluation": 20262098}
SEED_SIGNAL = 20262099
SEED_POLICY = 20262093
WORLD_FIELDS = ("log_r_shift", "log_m_scale_non", "log_f0_shift", "B0_center", "c", "q", "drift", "mu", "nu")


def _load(name, filename):
    spec = importlib.util.spec_from_file_location(name, SRC / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def load_worlds(ids):
    rows = {}
    with WORLDS_CSV.open(newline="") as f:
        for r in csv.DictReader(f):
            w = int(r["world"])
            if w in ids:
                rows[w] = {k: float(r[k]) for k in WORLD_FIELDS}
    missing = set(ids) - set(rows)
    if missing:
        raise ValueError(f"worlds not in {WORLDS_CSV}: {sorted(missing)}")
    return rows


def _int_seed(*parts):
    return int(np.random.SeedSequence([int(p) for p in parts]).generate_state(1)[0])


def run_world(args):
    world_id, world, n, timing = args
    bench = _load("trackc_policy_benchmark_225", "211_trackc_policy_benchmark.py")
    grid = _load("trackc_signal_grid_225", "212_trackc_signal_fisher_grid.py")
    model_grid = tuple(SignalModelParameters(*row) for row in grid.parameter_grid())
    settings = bench.PolicyBenchmarkSettings(signal_f0_bounds=F0_REFERENCE_BOUNDS)
    if timing:
        scen_seed = {r: [SEED_TIMING, world_id, k] for k, r in enumerate(SEED_SCEN)}
        sig = (_int_seed(SEED_TIMING, world_id, 10), _int_seed(SEED_TIMING, world_id, 11))
        pol = [_int_seed(SEED_TIMING, world_id, 20 + k) for k in range(5)]
    else:
        scen_seed = {r: [s, world_id] for r, s in SEED_SCEN.items()}
        sig = (_int_seed(SEED_SIGNAL, world_id, 0), _int_seed(SEED_SIGNAL, world_id, 1))
        pol = [_int_seed(SEED_POLICY, world_id, k) for k in range(5)]
    scen = {r: calibration.draw_patients(world, n, seed=scen_seed[r]) for r in SEED_SCEN}
    for s in scen.values():
        s.setdefault("a_sr", np.ones(n))
        s.setdefault("a_rs", np.ones(n))
    eval_obs, _ = generate_integrated_signals(n, q=SIGNAL.q, a=SIGNAL.a, b=SIGNAL.b, d=SIGNAL.d,
                                              seed=sig[0], f0=scen["evaluation"]["f0"])
    cal_obs, _ = generate_integrated_signals(n, q=SIGNAL.q, a=SIGNAL.a, b=SIGNAL.b, d=SIGNAL.d,
                                             seed=sig[1], f0=scen["calibration"]["f0"])
    wid = f"w{world_id}"
    ids = {r: tuple(f"{wid}-{r}-{i:04d}" for i in range(n)) for r in SEED_SCEN}
    t0 = time.perf_counter()
    with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
        res = bench.run_shared_policy_world(
            world_id=wid,
            selection_scenarios=scen["selection"], calibration_scenarios=scen["calibration"],
            evaluation_scenarios=scen["evaluation"],
            selection_patient_ids=ids["selection"], calibration_patient_ids=ids["calibration"],
            evaluation_patient_ids=ids["evaluation"],
            calibration_observations=cal_obs, evaluation_observations=eval_obs,
            model_parameters=model_grid, signal_generation_parameters=SIGNAL,
            signal_generation_seed=sig[0], calibration_signal_generation_seed=sig[1],
            signal_generation_mri_template_sha256=None,
            selection_scenario_seed=scen_seed["selection"], calibration_scenario_seed=scen_seed["calibration"],
            evaluation_scenario_seed=scen_seed["evaluation"],
            selection_seed=pol[0], q_training_seed=pol[1], calibration_seed=pol[2],
            evaluation_seed=pol[3], schedule_mixture_seed=pol[4],
            settings=settings, include_ambiguity_controller=True, include_matched_no_signal=True,
        )
    elapsed = time.perf_counter() - t0
    if timing:
        return {"world": world_id, "n": n, "seconds": elapsed}
    per_patient = {
        arm: {k: np.asarray(v, dtype=float).tolist() for k, v in out.items()
              if isinstance(v, np.ndarray) and v.shape == (n,) and np.issubdtype(v.dtype, np.number)}
        for arm, out in res["arm_outcomes"].items()
    }
    meta = {k: _jsonable(v) for k, v in res.items() if k not in ("arm_outcomes", "paired_contrasts",
                                                                 "primary_paired_contrast")}
    return {"world": world_id, "n": n, "seconds": elapsed, "per_patient": per_patient, "meta": meta}


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist() if x.size <= 64 else {"mean": float(np.mean(x)), "n": int(x.size)}
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, (str, int, float, bool)) or x is None:
        return x
    return repr(x)[:200]


def check_seeds(timing):
    seeds = [SEED_TIMING] if timing else [*SEED_SCEN.values(), SEED_SIGNAL, SEED_POLICY]
    problems = [p for s in seeds for p in registry.check_free(scenario=(s, s), purpose="stage2_dev")]
    if problems:
        raise SystemExit("seed check failed:\n" + "\n".join(problems))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--workers", type=int, default=7)
    a = ap.parse_args(argv)
    check_seeds(a.timing)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if a.timing:
        worlds = load_worlds([PRIMARY_WORLDS[0]])
        out = run_world((PRIMARY_WORLDS[0], worlds[PRIMARY_WORLDS[0]], 4, True))
        (OUT_DIR / "timing.json").write_text(json.dumps(out, indent=1))
        print(json.dumps(out))
        return 0
    worlds = load_worlds(PRIMARY_WORLDS)
    jobs = [(w, worlds[w], a.n, False) for w in PRIMARY_WORLDS]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        recs = list(ex.map(run_world, jobs))
    doc = {"label": "SIMULATION; dev seeds; plan paper/trackc_controller_test_plan_2026-12-20.md",
           "n_per_cohort": a.n, "signal": vars(SIGNAL) if hasattr(SIGNAL, "__dict__") else list(SIGNAL),
           "runtime_s": time.time() - t0, "worlds": recs}
    (OUT_DIR / "results.json").write_text(json.dumps(doc, indent=1, default=str))
    print("wrote", OUT_DIR / "results.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
