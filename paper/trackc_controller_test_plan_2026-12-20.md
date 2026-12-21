# Track C controller test on the calibrated worlds (pre-registration, 2026-12-20)

Status: DEV test. SIMULATION only. Written before any controller outcome on these worlds was seen.
Script: src/225_trackc_controller_calibrated.py. Output: output/trackc_controller_calibrated_2026-12-20/.

## Why
Script 194 (paper/trackc_policy_rerun_plan_2026-12-20.md) showed headroom: an informed oracle beats the best
fixed schedule by a median of 15.8 d at 730 d on the 7 calibrated worlds. The oracle is not a usable method.
This test asks if the real belief-based controllers in script 211 get any of that headroom.

## Design (fixed now)
- Worlds: 119, 217, 306, 307, 366, 448, 471 (rows of output/trackc_stage2_C_calibration_mixture_drift_q/worlds.csv).
- Patients: trackc_calibration.draw_patients; 3 disjoint cohorts (selection, calibration, evaluation), N each.
  N is set by the timing check (largest N that finishes in about 8 h on 7 workers); it is written here before the run.
  **N = 20 per cohort (fixed 2026-12-21, before the run).** Timing check (world 119, N=4, fast controller):
  3926 s (output/trackc_controller_calibrated_2026-12-20/timing.json), so N=20 is about 5.5 h per world.
- Speed-up (commit 3dc7cd3): the minimax forecast scores all (model, pattern) blocks in one batched call.
  Bit-identical plans and outcomes to the loop (test_batched_forecast_matches_loop_exactly); replan 194.9 s -> 7.4 s.
  No setting changed.
- Signals: generate_integrated_signals, q=0.7, a=b=d=0.75 (the script 218 values). Assumed, not measured.
- Engine: run_shared_policy_world (script 211), default PolicyBenchmarkSettings with F0_REFERENCE_BOUNDS,
  include_ambiguity_controller=True, include_matched_no_signal=True.
- Seeds (stage2_dev block): scenario bases 20262096/97/98, signal base 20262099, policy base 20262093;
  timing check 20262094 (outcomes not saved).

## Questions and rules
- P1 (primary). finite_set_minimax_mpc minus the selected fixed schedule (best fixed on selection patients),
  RMST at tau, RANO endpoint: per world paired mean and 95% CI. PASS if the CI is above 0 in at least 5 of 7 worlds
  AND the median gain is above 0.
- P2. finite_set_minimax_mpc minus finite_set_minimax_no_signal_mpc (same planner, signal off). Shows if the signal,
  not the planner, gives the gain.
- P3. Best controller minus each simple scan rule in the 211 catalog (incl. nadir_k6_on1.25, resp_k6_th0.75).
- Report all arms. No retune of any setting on these worlds. A FAIL stays local and is reported.

## Weakest points
Simulation only; 7 worlds; dev seeds; signal strength is assumed; drift is assumed; the controller's
internal model does not include drift (model mismatch, by design); front12/front9 are not in the 211 catalog.
