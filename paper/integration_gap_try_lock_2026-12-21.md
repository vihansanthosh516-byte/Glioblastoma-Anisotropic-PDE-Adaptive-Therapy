# One limited try at the strong-effect gap: stop rule (2026-12-21, written before any code or result)

Question: does a choice rule that updates with the current effect estimate beat the published rule (Tao, Zeng and Lin 2020)?

- New rule ("info"): in rounds, refit the latent-label survival model with all checked labels. For each unchecked patient,
  w = q(1-q), q = P(loss | signal, survival, covariates, current fit), and d = the difference in the complete-data score if the
  label were loss or no loss (all model parameters). Check the patient that most reduces the variance of the log HR in the
  observed information (complete information minus the sum of w d d'). Update after each pick; refit between rounds.
- Rivals, same number of checks: random; unsure; impact (per-patient form of Tao); impact with the same rounds; Tao as
  published (strata of the signal, extreme residual tails, numerical allocation).
- Same estimator for all: raw signal + checked labels in one likelihood. Budgets 50 and 100. Log HR 0.5, 1.0, 1.5.
- Score: mean distance to the Cox log HR with the WGS label, averaged over the 6 cells.
- **PASS:** in one final run (240 runs per cell, seeds 8_400_000_000+), "info" is at least 10% lower than the best rival, and the
  paired 95% interval of the average difference excludes 0.
- At most two development versions (seeds 8_300_000_000+). If the final run fails, the search for a new Integration method
  stops, and the user decides about the real test with the published rule.
- Survival is simulated. LGG survival stays closed. Label records are the same 421 used before.

## Freeze note (before the final run)
Both development versions are used. Version 1: 0.0681, version 2 (adds signal-model learning): 0.0681, best rival impact_seq
0.0713 (`output/integration_gap_try_dev_v1_2026-12-21.json`, `output/integration_gap_try_dev_2026-12-21.json`). Neither met the 10% rule in development. The
frozen candidate is `info` (version 2), as coded in `src/integration_gap_try.py`. No rule is changed.
