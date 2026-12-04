# Track A hypermutation-at-recurrence, GLASS (development, exploratory)

Status: development, exploratory. GLASS is a spent development cohort; nothing here is confirmatory. Generated 2026-12-04T10:39:17. Seed 20261204.

Model: L2 logistic regression, C=1.0, class_weight balanced, no tuning; imputation, scaling and MYC-target z-scoring fit inside folds. 3-fold stratified CV x 100 repeats; AUROC = mean over repeats of pooled out-of-fold AUROC; 95% CI = patient bootstrap (1000 resamples, averaged over repeats).

## Primary cohort: IDHwt (sample-level, glass_pairs.py definition) (n=97, events=12)

| model | AUROC | 95% CI |
|---|---|---|
| B1_MGMT | 0.744 | 0.643 to 0.847 |
| B2_MGMT_cycles | 0.733 | 0.630 to 0.842 |
| B3_CELLO2_features | 0.441 | 0.264 to 0.605 |
| NEW | 0.754 | 0.648 to 0.855 |

NEW minus baseline (paired):

| baseline | diff | 95% CI |
|---|---|---|
| B1_MGMT | +0.009 | -0.104 to +0.120 |
| B2_MGMT_cycles | +0.021 | -0.071 to +0.111 |
| B3_CELLO2_features | +0.313 | +0.125 to +0.511 |

Ablations (NEW minus block):

| ablated model | AUROC | NEW minus ablated (95% CI) |
|---|---|---|
| NEW_minus_MMR | 0.764 | -0.010 (-0.057 to +0.035) |
| NEW_minus_RAD18 | 0.757 | -0.003 (-0.036 to +0.026) |
| NEW_minus_MKI67 | 0.745 | +0.009 (-0.026 to +0.045) |
| NEW_minus_MYC_target | 0.766 | -0.012 (-0.030 to +0.003) |
| NEW_minus_cycles_terms | 0.750 | +0.004 (-0.085 to +0.084) |

## Sensitivity cohort: IDHwt (merged patient/sample attributes) (n=102, events=12)

| model | AUROC | 95% CI |
|---|---|---|
| B1_MGMT | 0.752 | 0.645 to 0.848 |
| B2_MGMT_cycles | 0.747 | 0.630 to 0.852 |
| B3_CELLO2_features | 0.423 | 0.269 to 0.599 |
| NEW | 0.761 | 0.658 to 0.864 |

NEW minus baseline (paired):

| baseline | diff | 95% CI |
|---|---|---|
| B1_MGMT | +0.009 | -0.107 to +0.134 |
| B2_MGMT_cycles | +0.014 | -0.079 to +0.115 |
| B3_CELLO2_features | +0.338 | +0.144 to +0.510 |

Ablations (NEW minus block):

| ablated model | AUROC | NEW minus ablated (95% CI) |
|---|---|---|
| NEW_minus_MMR | 0.762 | -0.001 (-0.055 to +0.053) |
| NEW_minus_RAD18 | 0.764 | -0.003 (-0.036 to +0.026) |
| NEW_minus_MKI67 | 0.759 | +0.002 (-0.035 to +0.037) |
| NEW_minus_MYC_target | 0.769 | -0.008 (-0.023 to +0.005) |
| NEW_minus_cycles_terms | 0.762 | -0.002 (-0.087 to +0.079) |

## Limits

- 12 events: every interval is wide; point differences are not evidence of benefit.
- Cycles x hypermutation cross-tab in GLASS was seen before modelling, so any cycles effect is post hoc / exploratory.
- Most hypermutation is acquired during TMZ, so a primary-tumor score may be weak.
- CELLO2 re-implementation is a feature-level approximation, not CELLO2 itself.
- Label mixes the 2019 flag with a count >= 361 gap rule; CELLO2 pairs may overlap GLASS (unverified).
