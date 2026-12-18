# Integration rivals test — lock (2026-12-18, before the run)

SYNTHETIC data only. Design is the v3 design (output/integration_learn_design.json), unchanged.
Fresh settings: stage `test4` (seed 2_170_000_000), 54 random cells x 200 reps, data seeds 2_170_000_001+i.
Script: src/integration_qba_rivals.py; scorer src/integration_qba_rivals_score.py.

Rivals: naive Cox; MC-SIMEX (Kuchenhoff 2006, label only, known matrix, quadratic, 40 sims x 4 lambdas,
Stefanski-Cook variance); our regression calibration (rc); log-F(2,2).
Report-only (use extra truth data v3 never sees): generalized raking (Oh 2021 / Boe 2021) with a 20%
validation subset; validation-only weighted Cox.

Pass rules (v3):
1. Mean per-cell RMSE at least 3% below naive, MC-SIMEX, rc and logF22.
2. Mean coverage 0.93-0.97.
3. Lowest cell coverage >= 0.90.
4. No |estimate| > 3.

Not compared: exact Oh/Boe without a validation subset (they need one); BayesSenMC (same likelihood family).

- Run 1 was killed because the user restarted the computer (no npz or json written, no result seen). Rerun unchanged, same seeds.
