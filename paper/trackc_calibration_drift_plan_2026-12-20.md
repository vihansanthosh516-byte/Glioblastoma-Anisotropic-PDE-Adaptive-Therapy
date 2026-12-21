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

## Result (2026-12-20, dev seeds; SIMULATION; exploratory)
Verdict by the pre-registered rule: **PARTIAL (2 worlds)**.
| | mixture (old) | mixture_drift (new) |
|---|---|---|
| kept (median anchor) | 110 / 500 | 120 / 500 |
| landmark 12-vs-6 ok | 14 / 110 | 56 / 120 |
| controlled (both controls) | 11 | 45 |
| strictly MGMT-anchored | 5 | 2 |
| kept + controlled + MGMT-anchored | **0** | **2** (worlds 5 and 284) |
Sources: `output/trackc_stage2_C_calibration_mixture_drift/results.json`,
`output/trackc_stage2_D_negative_controls_mixture_drift/controls.csv`,
`output/trackc_stage2_K_stratified_anchor_mixture_drift/results.json`; old: `..._mixture/`.
- World 5: drift 0.157, q 0.354, dose-dense HR 0.921, landmark HR 0.895. World 284: drift 0.094, q 0.302, 0.911, 0.812.
- Drift moves the landmark HR toward the trial value, monotonically (kept worlds, by drift bin):
  0-0.05: mean lm HR 0.44 (7% ok); 0.05-0.10: 0.51 (26%); 0.10-0.15: 0.65 (42%); 0.15-0.20: 0.73 (65%); 0.20-0.25: 0.82 (86%).
- The binding constraint is now MGMT: unmethylated median ok 17/120, q ok 10/120 (methylated ok 111/120).
Weakest points: one more free axis (fits by chance are easier); drift assumed, not measured; 2 worlds is thin;
targets are medians and two HRs only; no radiotherapy; drift range [0, 0.25] may be too narrow (pass rate still
rising at 0.25), but widening it now would be a post-hoc change and needs its own pre-registration.

## Round 2 (pre-registered 2026-12-20, before the run)
Diagnosis from round 1 (`output/trackc_stage2_K_stratified_anchor_mixture_drift/results.json`): non-responder median
q50 118 d (target 155-186 d); q median 0.41 (target Wilson 0.289-0.356). Slow pooled anchor + fast non-responders
forces q up.
Change: family `mixture_drift_q` = round-1 axes, but q in [0.289, 0.356] (the MGMT-methylated share of RTOG 0525,
Wilson 95% of 245/762, `MGMT_METHYLATED_FRACTION_CI`; data, not a free fit) and drift in [0, 0.40].
Seeds 20262088-20262095, noise keys 1_897_000-1_897_400 (fresh). Same three stages, same rules:
WORKS >= 3 worlds kept + controlled + strictly MGMT-anchored; PARTIAL 1-2; FAILS 0.
Note: q_ok becomes nearly automatic by construction; the real test is unmeth_ok and meth_ok together with both controls.

## Round 2 result (2026-12-20, dev seeds; SIMULATION; exploratory)
Verdict by the pre-registered rule: **WORKS (8 worlds)**: 119, 217, 306, 307, 359, 366, 448, 471.
| | mixture | mixture_drift (r1) | mixture_drift_q (r2) |
|---|---|---|---|
| kept (median anchor) | 110/500 | 120/500 | 114/500 |
| landmark ok | 14 | 56 | 78 |
| controlled | 11 | 45 | 68 |
| strictly MGMT-anchored | 5 | 2 | 14 |
| all checks | 0 | 2 | **8** |
Sources: `output/trackc_stage2_{C_calibration,D_negative_controls,K_stratified_anchor}_mixture_drift_q/`.
Drift of passing worlds spans 0.05 to 0.39 (e.g. 217: 0.050, landmark HR 0.786; 307: 0.391, 0.972) - the data
do not pin drift down.
Weakest points (keep with the result):
- q_ok is true by construction now (q fixed to the MGMT share), so "strictly anchored" really tests the two
  stratified medians. Unmethylated median is still the hardest target: ok in 17/114 kept worlds (non-responder
  median q50 126 d vs target 155-186 d).
- 8 of 500 worlds (1.6%); dev seeds only; no sealed check yet.
- The calibration now uses a per-course drift that nobody has measured; drift is weakly identified.
- Targets: one pooled median, two MGMT medians, two trial HRs. Not full survival curves; no radiotherapy.
Next (needs its own pre-registration): sealed-seed replication of the 8-world set, and redo the Track C policy
comparisons (scripts 194, 205) only on these calibrated worlds.
