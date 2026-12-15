# Track A · discovery replay of DNA batch selection

**Evidence for a mathematical distinction. Weak evidence for a useful allocation.** The [prior calculation protocol](trackA_profile_opportunity_protocol_2026-12-14.md) fixed the existing genome-wide score as the illustration and specified both failure allowances. Each policy uses the same score vector within a fold. Results come from [one verified replay](../output/trackA_profile_opportunity.json) of previous PDC000204 out-of-fold scores. No assay ran and no new predictor was fitted.

| Allowed failed attempts per fold | Actual whole-gene zeros found with highest risks first | Best feasible high and low tails | Minimum width over all feasible batches | Median width reduction versus tails |
|---|---:|---:|---:|---:|
| 0 | 42 | 41 | 36 | 5.0% |
| 1 | 42 | 41 | 38 | 0.9% |

All policies replayed 42 slots over 5 small folds. The no-failure plan moved 9 specimens into the first batch relative to highest-risk-first, and the one-failure plan moved 8. Each beat the best feasible two-tail width in 4 folds. Despite the projected yield floor, highest-risk-first found more confirmed losses than the width-minimizing rule for every nonconstant score and both failure allowances in the [aggregate output](../output/trackA_profile_opportunity.json). The fitted calibration slope and its uncertainty were untested here.

**Weakest points.** The endpoint excludes the 11 historical mixed cases and uses only 87 retained binary records with 47 positives. Actual confirmation counts come from existing labels. The failure allowance changes uncertainty calculations without erasing known results. The nominal 90% floor controls the sum of model probabilities. In these queues it did not preserve the observed yield. The width measures uncertainty in the *profile score*, with no direct units in confirmed losses or the fitted slope. Folds share training data. No population inference or site workflow claim follows.

**Disposition.** Keep the algebra as a mathematical result. Withhold a practical superiority claim for this allocation. A tighter predicted floor chosen after seeing the replay would be exploratory. Do not suppress the loss of confirmations or replace it with the favorable width outcome. The [v2 draft](trackA_finish_plan_v2_2026-12-14.md) asks whether the method can support a documented calibration decision while preserving actual yield. If that claim cannot be justified, pursue a different allocation objective.

Reproduce with the project Python and **-W ignore src/trackA_profile_opportunity.py CACHE**. The [script](../src/trackA_profile_opportunity.py) verifies original label and score digests before enumeration. The prevalence predictions are constant within each fold, so no slope-width comparison is performed for that rule.
