# Track C calibration sealed replication — lock (2026-12-20, before the run)

User OK for spending sealed seeds: given in chat 2026-12-20 ("Yes, run sealed check").

## What is tested
The 8 worlds that passed every check on dev seeds in round 2 of `paper/trackc_calibration_drift_plan_2026-12-20.md`
(config `mixture_drift_q`; worlds 119, 217, 306, 307, 359, 366, 448, 471; parameters from
`output/trackc_stage2_C_calibration_mixture_drift_q/kept_worlds.csv`). Nothing is refit.

## Seeds (sealed, from the Stage 3 block; this run spends only a slice)
Controls + median re-check: patients [20262490, world], noise [2_390_000, world].
MGMT strata: patients [20262491, world], noise [2_390_100, world]. 3,000 fresh patients per world per stage.
The rest of the block (20262300-20262489, noise 2_300_000-2_389_999) stays reserved for the Stage 3 policy run.

## Method (frozen code)
Per world: `evaluate_world` of `src/193_trackc_negative_controls.py` (median re-check, dose-dense x2 HR in
[0.75, 1.00], 12-vs-6 landmark HR in [0.71, 1.38]) and of `src/201_trackc_stratified_anchor.py` (unmethylated median
155-186 d, methylated 201-341 d, q in Wilson CI). A world passes if `controlled` AND `all_ok`.
Script: `src/223_trackc_calibration_sealed.py`. Run once.

## Pre-registered reading
- REPLICATES: >= 5 of 8 worlds pass. PARTIAL: 3-4. FAILS: <= 2.
- Some drop-out is expected: each world was chosen because it passed on dev seeds (selection), and several sit near a
  target edge.
- Weakest points: 8 worlds; same simulator and same targets (this checks Monte Carlo luck, not model truth);
  drift is assumed.

## Result (2026-12-20; SIMULATION; sealed seeds)
Verdict: **REPLICATES — 7 of 8 worlds pass** (`output/trackc_calibration_sealed_2026-12-20/results.json`).
Passing: 119, 217, 306, 307, 366, 448, 471. World 359 fails only the unmethylated median (153.0 d vs 155-186 d).
Landmark 12-vs-6 HR on sealed seeds: 0.75 to 0.98, all inside the trial CI 0.71-1.38. Non-responder medians 153-185 d.
Weakest points: this checks Monte Carlo stability of the selected worlds, not whether the simulator is true; the
same targets were used to select them; drift is assumed; several worlds sit near target edges (217: 156.6 d, 366: 156.1 d).
