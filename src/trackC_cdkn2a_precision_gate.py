"""Track C loop 4, pre-lock: C1 precision gate (plan section 5).

Simulate GATE_N_SIM datasets with the observed ASCAT3-vs-label-a 2x2 table, the total post-landmark
event count, the observed prevalence and a true HR of 1.5 placed on the ASCAT3 label (label a is a
non-differential flip of ASCAT3 at the observed conditional rates). C1 runs for label a only if
 (i) projected 95% CI half-width of Delta = 1.96 x SD(Delta_hat over simulations) <= 0.223, and
 (ii) expected events among discordant patients >= 10.

Inputs: the pre-lock counts JSON (2x2 tables) plus an event source:
  --events-json  output/trackC_prelock_events_<date>.json  (plan item 5, limited outcome access), or
  --planning     F2 planning numbers (n at risk 125.8 of 143, 107 events) -- labelled PLANNING, NOT the gate.
Usage:
  python src/trackC_cdkn2a_precision_gate.py --counts output/trackC_prelock_counts_<d>.json --planning
"""
from __future__ import annotations

import argparse
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import trackC_cdkn2a_common as C
import trackC_cdkn2a_stats as S

F2_PLANNING = {"n_cohort": 143, "endpoints": {"OS": {"n_at_risk": 125.8, "events": 107.0},
                                              "PFI": {"n_at_risk": 125.8, "events": 107.0}},
               "source": "output/integration_feasibility_v2_2026-12-12.json power.strict_ASCAT3.A_3mo_landmark "
                         "(planning assumptions from published PFS shapes; same numbers used for OS and PFI)"}


def censoring_rate_for_event_fraction(lambdas: np.ndarray, f: float) -> float:
    """Exponential censoring rate mu with mean_i lambda_i / (lambda_i + mu) = f. f >= 1 -> 0 (no censoring)."""
    if f >= 1.0:
        return 0.0
    if f <= 0.0:
        raise ValueError("event fraction must be > 0")
    g = lambda mu: float(np.mean(lambdas / (lambdas + mu))) - f
    return brentq(g, 1e-12, 1e6)


def simulate_gate(table: C.Table2x2, n_analysis: int, event_fraction: float, n_sim: int = C.GATE_N_SIM,
                  seed: int = C.SEED, true_hr: float = C.GATE_TRUE_HR) -> dict:
    if table.n == 0 or (table.n11 + table.n10) == 0 or (table.n01 + table.n00) == 0:
        return {"evaluable": False, "reason": "2x2 table has an empty ASCAT3 row", "pass": False}
    n = int(round(n_analysis))
    p_ref = (table.n11 + table.n10) / table.n
    p_alt_given_del = table.n11 / (table.n11 + table.n10)
    p_alt_given_not = table.n01 / (table.n01 + table.n00)
    rng = np.random.default_rng(seed)
    deltas, disc_events, events, fails = [], [], [], 0
    beta_true = math.log(true_hr)
    for _ in range(n_sim):
        ref = (rng.random(n) < p_ref).astype(float)
        alt = np.where(ref == 1, rng.random(n) < p_alt_given_del, rng.random(n) < p_alt_given_not).astype(float)
        lam = np.exp(beta_true * ref)
        T = rng.exponential(1 / lam)
        mu = censoring_rate_for_event_fraction(lam, event_fraction)
        Cc = rng.exponential(1 / mu, n) if mu > 0 else np.full(n, np.inf)
        time = np.minimum(T, Cc)
        ev = T <= Cc
        if ev.sum() < 2 or ref.min() == ref.max() or alt.min() == alt.max():
            fails += 1
            continue
        fr = S.cox_fit(time, ev, ref[:, None], firth=True)
        fa = S.cox_fit(time, ev, alt[:, None], firth=True)
        deltas.append(fa.beta[0] - fr.beta[0])
        disc_events.append(int(np.sum(ev & (ref != alt))))
        events.append(int(ev.sum()))
    d = np.array(deltas)
    hw = 1.959963984540054 * float(np.std(d, ddof=1)) if len(d) > 1 else math.nan
    mde = float(np.mean(disc_events)) if disc_events else math.nan
    ok_i = bool(np.isfinite(hw) and hw <= C.GATE_HALF_WIDTH)
    ok_ii = bool(np.isfinite(mde) and mde >= C.GATE_MIN_DISCORDANT_EVENTS)
    return {"evaluable": True, "n_analysis": n, "event_fraction": event_fraction, "n_sim": n_sim,
            "n_sim_skipped_degenerate": fails, "seed": seed, "true_hr_on_ascat3": true_hr,
            "p_ascat3_deleted": p_ref, "p_alt_del_given_ascat3_del": p_alt_given_del,
            "p_alt_del_given_ascat3_not": p_alt_given_not,
            "mean_delta_hat": float(np.mean(d)) if len(d) else math.nan,
            "projected_ci_half_width": hw, "expected_events_discordant": mde,
            "expected_events_total": float(np.mean(events)) if events else math.nan,
            "criterion_i_half_width_le_0.223": ok_i, "criterion_ii_discordant_events_ge_10": ok_ii,
            "pass": ok_i and ok_ii}


def run_gate(counts: dict, events: dict, n_sim: int, seed: int) -> dict:
    """counts: pre-lock counts JSON; events: {'n_cohort', 'endpoints': {ep: {'n_at_risk', 'events'}}}."""
    res = {}
    n_cohort = events["n_cohort"]
    for a in C.ALT_CALLERS:
        t = counts["c0_agreement_main_cohort"][f"ascat3_vs_{a}"]["table"]
        table = C.Table2x2(t["both_deleted"], t["ref_only"], t["other_only"], t["neither"])
        res[a] = {}
        for ep in C.ENDPOINTS:
            e = events["endpoints"][ep]
            # |S_a| inside the landmark set is unknown before lock; projected proportionally.
            n_a = table.n * e["n_at_risk"] / n_cohort
            f = e["events"] / e["n_at_risk"]
            res[a][ep] = simulate_gate(table, n_a, f, n_sim, seed)
            res[a][ep]["n_analysis_projection"] = "|S_a| in cohort x (n at risk after landmark / cohort n)"
        res[a]["c1_runs_for_label"] = bool(all(res[a][ep]["pass"] for ep in C.ENDPOINTS))
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True, type=Path)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--events-json", type=Path)
    g.add_argument("--planning", action="store_true")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    counts = json.loads(a.counts.read_text())
    if counts.get("feasibility_stop", {}).get("c1_dropped"):
        print("feasibility stop: |S_a| < 100 for both labels; C1 dropped, gate not run")
    if a.planning:
        events, mode = F2_PLANNING, "planning"
    else:
        ev = json.loads(a.events_json.read_text())
        events = {"n_cohort": ev["n_cohort"], "endpoints": {ep: {"n_at_risk": ev["endpoints"][ep]["n_event_free_at_landmark"],
                                                                 "events": ev["endpoints"][ep]["events_after_landmark"]}
                                                            for ep in C.ENDPOINTS}, "source": str(a.events_json)}
        mode = "gate"
    date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    out = a.out or C.OUTPUT / f"trackC_prelock_precision_gate_{mode}_{date}.json"
    res = {"plan": str(C.PLAN.relative_to(C.ROOT)), "mode": mode,
           "status": ("PLANNING events (F2 assumptions, not observed counts); valid as the lock gate only when the "
                      "lock file declares GATE_MODE: planning as a deviation"
                      if mode == "planning" else "precision gate on observed total events (no exposure split)"),
           "created_utc": datetime.now(timezone.utc).isoformat(), "counts_json": str(a.counts),
           "counts_sha256": C.sha256_file(a.counts), "events_input": events,
           "rule": {"half_width_max": C.GATE_HALF_WIDTH, "min_discordant_events": C.GATE_MIN_DISCORDANT_EVENTS,
                    "true_hr": C.GATE_TRUE_HR, "n_sim": C.GATE_N_SIM, "seed": C.SEED,
                    "c1_for_label_requires": "gate passes for both OS and PFI (implementation choice; confirm at lock)"},
           "feasibility_stop": counts.get("feasibility_stop"),
           "labels": run_gate(counts, events, C.GATE_N_SIM, C.SEED)}
    C.write_json_new(out, C.clean_for_json(res))
    print(f"wrote {out}")
    for lab, r in res["labels"].items():
        print(lab, {ep: (round(r[ep].get("projected_ci_half_width", float("nan")), 3),
                         round(r[ep].get("expected_events_discordant", float("nan")), 1), r[ep]["pass"])
                    for ep in C.ENDPOINTS})


if __name__ == "__main__":
    main()
