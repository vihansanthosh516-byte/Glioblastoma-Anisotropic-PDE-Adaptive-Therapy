# A23-R · All frozen comparisons

The [preregistered test](../paper/trackA_a23_prereg_R_2026-12-12.md) assigned the primary decision to the discovery-selected constrained rule at its buffered cutoff. Every other row is descriptive. No new model was selected here.

The [full CSV](trackA_a23_benchmarks.csv) has one row per method, cohort and cutoff. It includes all operating counts, exact intervals, the original and buffered thresholds and paired probability comparisons. A blank precision means no referrals. Discovery p-values are omitted. A self-comparison has no sign test. The column selected_policy identifies the fixed pipeline in each cohort.

## Probability estimates

Sources are [out-of-fold discovery](trackA_a23_review.json) and [confirmation](trackA_a23_confirmation/aggregate.json). Brier is the mean squared error of the predicted probabilities. Lower is better. AUC is ROC area. AP is average precision. Gap is mean predicted probability minus the observed fraction, in percentage points. A positive gap means overprediction. Only the first Brier column uses discovery.

| Method | Discovery Brier | Test Brier | Test AUC | Test AP | Test gap, pp |
|---|---:|---:|---:|---:|---:|
| Prevalence | 0.2485 | 0.2528 | 0.500 | 0.484 | +5.5 |
| CDKN2A only | 0.0384 | 0.0811 | 0.923 | 0.869 | +6.2 |
| Three genes | 0.0344 | 0.0846 | 0.931 | 0.873 | +2.1 |
| CNVkit | 0.0675 | 0.1218 | 0.929 | 0.932 | +2.7 |
| Same inputs, unrestricted | 0.0184 | 0.1529 | 0.917 | 0.886 | +14.0 |
| Genome-wide elastic net | 0.0467 | 0.0674 | 0.966 | 0.950 | +6.6 |
| RCANE | 0.1271 | 0.1234 | 0.928 | 0.917 | +2.9 |
| CNAPE | 0.0397 | 0.0793 | 0.948 | 0.925 | +6.5 |
| CopyKAT | 0.1545 | 0.1127 | 0.921 | 0.906 | -0.7 |
| Frozen primary rule | 0.0184 | 0.1529 | 0.917 | 0.886 | +14.0 |
| Split locus | 0.0294 | 0.1271 | 0.924 | 0.890 | +10.8 |
| Split without tissue context | 0.0395 | 0.1059 | 0.929 | 0.906 | +0.8 |
| Split without flanks | 0.0404 | 0.0934 | 0.938 | 0.865 | +9.0 |
| Split with nonlocal controls | 0.0287 | 0.0726 | 0.963 | 0.949 | +4.5 |
| Split locus only | 0.0437 | 0.0822 | 0.930 | 0.871 | +2.2 |

## Referral counts on the same 62 held-out specimens

All counts use the [same reference calls](trackA_a23_confirmation/aggregate.json), including 30 whole-gene losses. Both [sets of thresholds](trackA_a23_release/policy.json) came from discovery. The original rule targets 90% recall. The buffered rule targets 95% within the discovery budget. Ties are included. A constant prevalence estimate can select everyone or no one. The [protocol](../paper/trackA_a23_prereg_R_2026-12-12.md) defines the fallback.

| Method | Original first | Found | Missed | Deferred | Buffered first | Found | Missed | Deferred |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Prevalence | 62 | 30 | 0 | 0 | 0 | 0 | 30 | 62 |
| CDKN2A only | 32 | 28 | 2 | 30 | 32 | 28 | 2 | 30 |
| Three genes | 31 | 27 | 3 | 31 | 31 | 27 | 3 | 31 |
| CNVkit | 28 | 24 | 6 | 34 | 33 | 27 | 3 | 29 |
| Same inputs, unrestricted | 34 | 27 | 3 | 28 | 37 | 29 | 1 | 25 |
| Genome-wide elastic net | 30 | 28 | 2 | 32 | 35 | 29 | 1 | 27 |
| RCANE | 35 | 28 | 2 | 27 | 35 | 28 | 2 | 27 |
| CNAPE | 31 | 27 | 3 | 31 | 32 | 28 | 2 | 30 |
| CopyKAT | 40 | 29 | 1 | 22 | 40 | 29 | 1 | 22 |
| Frozen primary rule | 34 | 27 | 3 | 28 | 37 | 29 | 1 | 25 |
| Split locus | 32 | 26 | 4 | 30 | 36 | 29 | 1 | 26 |
| Split without tissue context | 30 | 26 | 4 | 32 | 30 | 26 | 4 | 32 |
| Split without flanks | 35 | 29 | 1 | 27 | 35 | 29 | 1 | 27 |
| Split with nonlocal controls | 31 | 27 | 3 | 31 | 31 | 27 | 3 | 31 |
| Split locus only | 30 | 26 | 4 | 32 | 31 | 27 | 3 | 31 |

## Paired gain and the separate split-locus claim

Gain equals the row method's Brier minus the named model's Brier. Positive favors the named model. The [test output](trackA_a23_confirmation/aggregate.json) supplies means, paired 95% percentile intervals from 5,000 patient resamples of fixed predictions, and the one-sided sign tests. The [discovery selection](trackA_a23_selection.json) supplies the earlier comparison. A win requires an individual reduction strictly above 0.02. The [superiority rule](../paper/trackA_a23_prereg_R_2026-12-12.md) required passing every original baseline. The last rows are explanatory controls. The discovery stop already precluded a superiority claim.

| Method | Test gain of frozen rule [95% interval] | Discovery split gain | Test split gain [95% interval] | Test split wins | Sign p |
|---|---:|---:|---:|---:|---:|
| Prevalence | 0.0999 [0.016 to 0.173] | 0.2191 | 0.1257 [0.048 to 0.193] | 52 | 2.857e-08 |
| CDKN2A only | -0.0718 [-0.139 to -0.015] | 0.0090 | -0.0460 [-0.101 to 0.000] | 3 | 1 |
| Three genes | -0.0684 [-0.134 to -0.014] | 0.0050 | -0.0425 [-0.093 to -0.002] | 4 | 1 |
| CNVkit | -0.0311 [-0.097 to 0.033] | 0.0380 | -0.0053 [-0.060 to 0.051] | 9 | 1 |
| Same inputs, unrestricted | 0.0000 [0.000 to 0.000] | -0.0110 | 0.0258 [0.001 to 0.059] | 9 | 1 |
| Genome-wide elastic net | -0.0855 [-0.154 to -0.025] | 0.0172 | -0.0597 [-0.118 to -0.007] | 6 | 1 |
| RCANE | -0.0295 [-0.112 to 0.047] | 0.0977 | -0.0037 [-0.078 to 0.067] | 34 | 0.2629 |
| CNAPE | -0.0736 [-0.138 to -0.019] | 0.0103 | -0.0477 [-0.102 to -0.004] | 8 | 1 |
| CopyKAT | -0.0402 [-0.124 to 0.039] | 0.1251 | -0.0143 [-0.089 to 0.056] | 28 | 0.8129 |
| Frozen primary rule | Self | -0.0110 | 0.0258 [0.001 to 0.059] | 9 | 1 |
| Split locus | -0.0258 [-0.059 to -0.001] | Self | Self | — | — |
| Split without tissue context | -0.0471 [-0.117 to 0.017] | 0.0100 | -0.0212 [-0.078 to 0.031] | 3 | 1 |
| Split without flanks | -0.0595 [-0.109 to -0.019] | 0.0110 | -0.0337 [-0.069 to -0.006] | 1 | 1 |
| Split with nonlocal controls | -0.0803 [-0.138 to -0.031] | -0.0008 | -0.0545 [-0.098 to -0.018] | 3 | 1 |
| Split locus only | -0.0707 [-0.136 to -0.018] | 0.0142 | -0.0449 [-0.095 to -0.005] | 4 | 1 |

Intervals describe these frozen scores. They do not include uncertainty from refitting, choosing the pipeline or changing institutions. The [paired audit](trackA_a23_readback.json) records which method uniquely found a loss as aggregate counts. The [workload audit](trackA_a23_workload.json) checks gains, sign tails and the effect of mixed calls on the archive queue.

[Return to the result](../paper/trackA_a23_result_2026-12-13.md)
