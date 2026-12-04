# Track A hypermutation within MGMT-methylated/low (development, exploratory)

Generated 2026-12-04T10:48:30. Seed 20261204.

IDHwt cohort n=97, events=12; expr_MGMT cohort median=2.679.
Subgroup: methylated n=25; MGMT-missing and expr_MGMT<median n=21; total n=46, events=10.
Subgroup complement (unmethylated, or missing with high expr): n=51, events=2.
Cycles recorded in subgroup: 34/46.

Model: L2 logistic C=1, balanced, no tuning; 3-fold x100; bootstrap 1000 valid resamples (patient-level).

| model | AUROC | 95% CI | CI excludes 0.5 |
|---|---|---|---|
| cycles alone | 0.512 | 0.274 to 0.750 | no |
| score alone (extra) | 0.357 | 0.290 to 0.419 | no |
| candidate: score + cycles | 0.468 | 0.246 to 0.712 | no |

Candidate minus cycles alone: -0.044 (95% CI -0.109 to +0.020).

Limits: small n and few events; subgroup rule seen with outcome counts only (not tuned); cycles missing in many; GLASS spent/dev cohort; label mixes 2019 flag with count>=361 rule; exploratory, no clinical claim.