# Track C calibration fix: per-course efficacy drift (pre-registered 2026-12-20, before any run)

## Diagnosis (from existing outputs, dev seeds)
- Mixture family: 110/500 worlds match the RTOG 0525 standard-arm median; 11 pass the negative controls; 5 match the
  MGMT-stratified medians and q (`output/trackc_stage2_K_stratified_anchor_mixture/results.json`); **0 do both**.
- For the 5 MGMT-anchored worlds the binding failure is the 12-vs-6-course landmark control (GEINO 14-01 HR 0.99,
  95% CI 0.71-1.38): simulated HR 0.69, 0.61, 0.78, 0.34, 0.36 (worlds 7, 9, 33, 174, 362;
  `output/trackc_stage2_D_negative_controls_mixture/controls.csv`, column lm_hr). Dose-dense passes in 4 of 5.
- Reading: the model says 6 more TMZ courses help a lot; the trial says no. The model lacks a reason why late courses lose
  effect (acquired resistance, MGMT induction, tachyphylaxis).

## Fix
New world family `mixture_drift` = mixture axes + `drift` in [0, 0.25]: each treated course multiplies the kill
strength m by (1 - drift). This uses the existing simulator mechanism (`src/trackc_sim.py:517-518, 731-732`);
the simulator is not edited. ASSUMED mechanism; drift is not measured.

## Runs (dev seeds only, fresh): config `mixture_drift`
192 (stage C), 193 (stage D), 201 (stage K). Seeds 20262080-20262087, noise keys 1_895_000-1_895_400.

## Pre-registered reading
- FIX WORKS if >= 3 worlds are kept (median anchor) AND controlled (both negative controls) AND strictly
  MGMT-anchored (unmeth_ok, meth_ok, q_ok). PARTIAL if 1-2. FAILS if 0.
- Also report the drift values of those worlds, and the landmark HR distribution vs drift (does drift move lm_hr toward 1?).
- Weakest points: one more free axis makes fitting easier (more worlds can match by chance); drift is an assumed
  mechanism; targets are medians and two HRs, not full survival curves; no radiotherapy in the model.
