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
