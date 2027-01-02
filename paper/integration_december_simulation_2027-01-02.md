# Integration: the joint A, B and C simulation (run December 2026), final write-up

**Simulation only. Result: inconclusive.** This replaces the wording in `trackc_eval_result_2026-12-04.md`; no number changed and nothing was rerun.

## Question
Two made-up signals, one gene-like (Track A's role) and one MRI-like (Track B's role), are given to a treatment controller (Track C). Does a controller that allows the two signals to be linked do better than the same controller told they are not linked (d = 0)?

## Result
317 simulated worlds per response family, 2 virtual patients per world. Score = the earlier of two progression times (capped at 730 days) minus 5 days per treatment course. Intervals are 95% across both families. The rule needed both lower bounds above 0 and both half-widths at most 14 days.

| Comparison (days) | Single family | Mixture family |
|---|---|---|
| **Link allowed minus d = 0 (main)** | -5.1 [-17.1, 7.9] | +0.8 [-15.5, 14.2] |
| Both signals minus gene only | -5.3 [-17.9, 7.6] | -2.9 [-18.9, 11.5] |
| Both signals minus MRI only | -10.8 [-24.3, 2.2] | +3.8 [-12.4, 17.0] |
| Both signals minus no signal (see flaw 2) | -6.9 [-19.7, 6.7] | -2.3 [-20.9, 12.1] |

The main mixture half-width was 14.9 days, above the 14-day limit, so the result is inconclusive, not "no effect". The sensitivity runs (scans every 28, 56 or 112 days, 10% missed scans, course cost 0 or 10 days) and both EARF runs were not positive either. Source: `output/trackc_v2_eval_analysis_2026-12-04/*.json`.

## Flaws found afterwards (2027-01-02)
1. **The main controller could not use the direction of either signal.** Its model set holds both signs of every link (a, b, d in {-0.5, 0, 0.5}, `configs/trackABC_integrated_v2.json`) and it plans for the worst model (`src/216_trackc_robust_signal_ambiguity.py`). Flipping the gene report or the MRI sign only reorders the models. A check with 8 made-up patients gave 0 changed treatment plans when either was flipped, for the full and d = 0 controllers, and for the gene report in the gene-only arm. So this run does not test whether gene or MRI information helps treatment. EARF uses a different set, did respond to the signals, and was also not positive.
2. **The no-signal arm used a different planner** (`src/211_trackc_policy_benchmark.py`). "Both signals minus no signal" mixes two differences. The two course-cost runs where it was below 0 in the mixture family must not be read as signals doing harm.

## Other limits
- The signals are assumed, not measured. No patient data links the tracks here.
- Planned but not run: the useless-signal and reversed-signal controls, and the five truth settings outside the controller's own grid.
- Temozolomide only, no radiotherapy. The interval method had no human statistician's review.
- The raw per-world files are not in the repo.

## What can be said
"In a prespecified simulation, a controller that allowed the gene-like and MRI-like signals to be linked showed no demonstrated benefit over one that did not. The result is inconclusive, and a later check showed that the design could not use the direction of the signals."

Do not rerun this design.

## Real-data checks beside it
Six checks of MRI against tumor biology or survival gave no confirmed link: TCGA (91 patients), Hu 2023 (25), CPTAC with Ivy GAP (49), UPENN survival (394), and the two January pilots, Mathur (10) and STEMRI (10) (`integration_failure_diagnosis_2026-11-14.md`; the pilots are on branch `codex/rowfix-integration-closeout`).
