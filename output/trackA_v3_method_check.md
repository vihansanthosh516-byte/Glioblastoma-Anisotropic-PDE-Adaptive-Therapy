# Track A v3 preliminary method check

**Decision: method novelty fails as stated.** The mixture constraints may be application-specific. Worst-case logistic fitting and lower-endpoint selection are standard constructions. Require a matched simple comparator and independent evidence of better confirmation yield before treating the combination as a contribution. No empirical performance or calibration was tested here.

## Algebra and equivalence

For fixed reference profiles and positive bounded RNA fraction, define each specimen's feasible tumor profiles as in the candidate. For score `s(m) = b + wᵀm`, write `L_i = min s(m)` and `U_i = max s(m)`. These are linear programs after the stated transformation. For a binary label `y_i` in {-1,+1}, worst-case logistic loss is `log(1 + exp(-L_i))` for a positive label and `log(1 + exp(U_i))` for a negative label. Minimizing their sum plus regularization is adversarial logistic training over the product of the specimen uncertainty sets. This equivalence assumes independent choices of feasible profiles per specimen. If references or other unknowns must be shared, summing individual worst cases is generally conservative and need not equal the joint worst case. The score bounds depend on `w`, so they must be recomputed or jointly optimized during fitting.

For a fixed size `k`, maximizing the worst-case sum of selected scores over independent intervals selects the `k` largest lower endpoints. This is a score objective. It becomes a worst-case expected count only if the intervals truly bound the relevant conditional probabilities and the additive expected-count objective applies. No independence of outcomes is needed for linearity of expectation. Shared feasible mixtures can make the rectangular bound conservative. A selected set is strictly certified by `min(selected L) > max(unselected U)` under independent intervals. This is sufficient with shared constraints as well. It certifies ordering of model scores only.

If calibration is `g(c,d) = sigmoid(a + b c + h d)` for midpoint `c` and full width `d`, baseline ranking is by `b c + h d`. Substituting the lower score `c - d/2` while keeping width fixed gives ranking by `b c + (h - b/2)d` for positive `b`. Thus the proposed rule is exactly a width-penalized linear ranker in this case. Fit or prespecify a simple width-penalty comparator using identical discovery data and capacity. If calibration uses only the score, the same rule ranks `c - d/2`. A nonlinear map need not reduce to a fixed width penalty. Define the map and fallback policy explicitly.

An ordinary frozen linear predictor wrapped in the same feasible-set optimization produces the same kind of intervals and can use the same ranking rule. Compare this against robust fitting with midpoint allocation and robust fitting with lower-endpoint allocation to isolate training from allocation. Include the existing point adjustment and RNA-only models. A gain over midpoint ranking alone cannot identify which part is useful.

## Calibration and validation

The mixture interval bounds a score under assumptions. It does not give a confidence interval for the deletion probability. A calibration map fitted on midpoint and width estimates the observed outcome frequency conditional on those features. Evaluating that map at a shifted lower endpoint does not establish a calibrated probability or a lower confidence bound. Call it a decision score unless coverage is separately justified.

Generate out-of-fold discovery scores with patient-grouped splits. Fit preprocessing, reference choices learned from discovery, feature selection and hyperparameters inside training folds. Use nested splitting when selecting the calibration form or tuning the policy. Fit the final calibrator on out-of-fold predictions and assess the whole pipeline on independent data. Freeze all choices before external evaluation. Report calibration intercept, slope with confidence intervals, a calibration curve, Brier score and prevalence fallback frequency. Check performance and reference-model failure by prespecified quality stratum. Calibration is population dependent and may shift across sites. Cross-fitting does not demonstrate transport. Compute paired yield differences at equal attempt budgets with patient-level uncertainty, including failed assays and every fallback. Report disagreement counts and their outcomes. Do not count simulated mixtures as independent patients.

## Prior work and limits

- [El Ghaoui, Lanckriet and Natsoulis, Robust Classification with Interval Data](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2003/5772.html) explicitly treats worst-case logistic regression with interval uncertainty. The proposed mixture set differs in shape, while the optimization principle is established.
- [Goldberg, Fanti and Shah, A Principled Approach to Randomized Selection under Uncertainty](https://proceedings.nips.cc/paper_files/paper/2025/hash/4f8e111ded21cd118df188e5a0b3ec9f-Abstract-Conference.html) studies interval top-k selection with a different worst-case objective. It is close prior art for uncertainty-aware allocation, without establishing equivalence to the proposed sum-of-scores rule.
- [DeepDeconUQ](https://pmc.ncbi.nlm.nih.gov/articles/PMC12162100/) estimates malignant cell fraction intervals from bulk RNA. It does not establish the proposed RNA-fraction bounds or CDKN2A confirmation yield.
- [Classifier calibration survey](https://link.springer.com/article/10.1007/s10994-023-06336-7) covers probability calibration. [External validation guidance](https://www.bmj.com/content/384/bmj-2023-074820) supports independent calibration assessment.

## Reproducible search record

Search date 2026-12-14. Counts below are distinct result references returned by the search tool in short mode for each individual query. The tool did not provide total indexed hit counts. Counts may include duplicate publications at different URLs and are not counts of unique papers.

| Exact query | Returned references |
| --- | ---: |
| `"interval" "maximin" "top-k" ranking lower bounds selection` | 18 |
| `"robust" "logistic regression" "interval data" worst case classification` | 18 |
| `"lower bounds" "top k" "maximin" interval selection ranking` | 18 |
| `"adversarial training" "calibration" probability logistic regression calibration` | 22 |
| `"tumor" "RNA" "deconvolution" "uncertainty" classification robust prediction` | 17 |

The search found no demonstrated unique capability for this exact clinical research endpoint. This is a bounded search, not proof of absence. The immediate blocker is independent evidence that the reference mixture bounds cover plausible real specimens and that changing the allocation improves confirmed yield against matched simpler methods.
