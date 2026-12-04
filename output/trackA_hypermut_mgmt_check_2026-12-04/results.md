# Track A hypermutation: MGMT signal decomposition (development, exploratory)

Primary cohort IDH-wt n=97, events=12. Same CV, model and bootstrap as hypermut_models.py. 12 events: all intervals wide.

| model | n | events | AUROC | 95% CI |
|---|---|---|---|---|
| M1_methylation_only | 64 | 7 | 0.820 | 0.745 to 0.889 |
| M2_missing_flag_only | 97 | 12 | 0.453 | 0.339 to 0.569 |
| M3_expression_only | 97 | 12 | 0.546 | 0.382 to 0.707 |
| M4_expr_plus_meth_plus_flag | 97 | 12 | 0.719 | 0.616 to 0.817 |

MGMT status x hypermutant:

| status | hypermutant | not | total |
|---|---|---|---|
| Methylated | 7 | 18 | 25 |
| Unmethylated | 0 | 39 | 39 |
| Missing | 5 | 28 | 33 |
