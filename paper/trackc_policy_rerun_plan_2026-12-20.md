# Track C policy rerun on calibrated worlds — pre-registered (2026-12-20, before the run)

Script 194 (regime map, frozen code) with `--config mixture_drift_q` (dev seeds of that config: evaluation 20262091,
selection 20262092, noise 1_897_200; unspent until now). It runs on all 68 controlled worlds of
`output/trackc_stage2_D_negative_controls_mixture_drift_q/controlled_worlds.csv`.

PRIMARY set: the 7 worlds that passed every check on dev AND on sealed seeds: 119, 217, 306, 307, 366, 448, 471
(`output/trackc_calibration_sealed_2026-12-20/results.json`). Secondary: all 68 controlled worlds.
Comparison: the old mixture regime map (`output/trackc_stage2_E_regime_map_mixture/`, 11 controlled worlds that
failed the MGMT anchors).

Reported, per arm, on the RANO-like endpoint (3b) and the old endpoint (3a): paired gain in restricted mean TTP at
365 and 730 d vs soc6, worst-10% paired regret, courses used; median and range over the primary worlds.
Questions fixed now:
Q1. Does any simple rule beat soc6 at 730 d (3b) in all 7 primary worlds? In how many?
Q2. Headroom: informed_family_max minus best_fixed at 730 d (3b), median over primary worlds (old value for comparison).
Q3. Do conclusions that held in the old mixture map flip sign in the calibrated worlds?
Weakest points: 7 worlds; simulation only; dev seeds; simple rules only (no particle-filter controllers);
drift is assumed and makes late courses weaker by construction, which favours fewer courses.

## Results (2026-12-20, script 194 + 224; SIMULATION, dev seeds, descriptive)
Source: output/trackc_policy_rerun_summary_2026-12-20.json.
- Q1. 4 simple rules beat soc6 at 730 d (3b) with CI above 0 in all 7 primary worlds: front12, front9, nadir_k6_on1.25, resp_k6_th0.75. Gains are small (median 1.5-6.6 d). raw_zhang_1.0_0.5 wins in 6/7.
- Q2. Headroom informed_family_max minus best_fixed: median 15.8 d (range 10.6-20.6) in the 7 worlds; 13.6 d over all 68 controlled worlds; old mixture map 16.2 d (n 11). Headroom holds.
- Q3. Yes, 11 old conclusions flip sign (|old| > 2 d). Short-trigger rules (nadir_k3, resp_k3_th1.0, paced3) went from +6 to +15 d to about -2 to -4 d. Old gains for early-stop rules do not survive calibration.
- Weakest point: drift is assumed and penalises late courses by construction; 7 worlds only; informed arms are oracle bounds, not real controllers.
