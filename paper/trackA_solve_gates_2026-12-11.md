# Track A gate A06: reconstruct joint B7-H3/EGFR positivity from separate marker counts

## Problem and scope

GBM spatial researchers can obtain the proportions of tumor cells positive for B7-H3 and EGFR separately. Neither proportion identifies how many tumor cells express both proteins. The practical question is whether a model trained on archived multiplex data can improve estimates for a new specimen when it receives only the separate counts, tumor-cell denominators and a shared tile grid. An unbiased joint fraction matters for interpreting spatial tumor expression. This is an assay benchmark with masked inputs from a single acquisition. An independent serial-stain validation would still be needed to assess assay and registration error.

## Sources and comparator inventory

- [Piyadasa and Oberlton et al., Cancer Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC13178252/) and the [bioRxiv version](https://www.biorxiv.org/content/10.1101/2025.03.12.642624v1) directly count same-cell antigen pairs. [Their code](https://github.com/angelolab/publications/tree/main/2024-Piyadasa_Oberlton_etal_Glioma/Figure_Generation) identifies the exact binary channels and tumor population. Direct counting gives the reference, with the paired measurements unavailable to the predictors.
- [Barish et al., Neoplasia](https://pmc.ncbi.nlm.nih.gov/articles/PMC9108993/) quantify spatial antigen patterns from stained sections. [MARQO](https://doi.org/10.1038/s41551-025-01475-9), [VALIS](https://github.com/MathOnco/valis), STalign and MARIO use images, coordinates for individual cells, or shared cell-level features for alignment. Their required inputs are absent at the benchmark's prediction interface. Pixel colocalization and same-cell colocalization also have different denominators.
- [Keren et al., Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC6132072/) use observed versus expected double positivity and lineage-conditioned permutations. The expectation under exchangeability is the independence comparator. Conditioning the expectation within fields or tiles uses the same principle.
- [Wakefield, JRSS A](https://www.stat.purdue.edu/~chuanhai/teaching/Stat598A/Wakefield_Ecology.pdf) and [Imai, Lu and Strauss](https://imai.sites.fas.harvard.edu/research/files/eiall.pdf) cover identification bounds, ecological regression and likelihood/Bayesian approaches using marginal tables. Classical unlabelled ecological likelihood models add assumptions to identify associations when paired reference data are missing. Here the training joint tables are observed, so use the supervised common-odds version, and the clipped ecological regression. The Fréchet bounds also yield a principled midpoint comparator.
- [scProSpatial](https://pmc.ncbi.nlm.nih.gov/articles/PMC12324605/) uses single-cell RNA, paired CITE-seq and protein imaging. [Proximity-guided graph learning](https://www.nature.com/articles/s41586-026-11003-7) predicts proximity targets from single-cell molecular and spatial features. Neither input is available from aggregate single-marker counts.

Run this fixed suite, each with identical patient folds and endpoints:

1. Patient-level independence from pooled marginals.
2. Cell-weighted average of field-level independence.
3. Cell-weighted average of tile-level independence.
4. Cell-weighted midpoint of tile Fréchet bounds.
5. Constant odds ratio fit on the development patient-level tables.
6. Constant odds ratio fit on the development tile tables.
7. Goodman-style, patient-weighted ecological regression at the tile level. Regress the EGFR marginal on the B7-H3 marginal, estimate overlap by multiplying the fitted EGFR-given-B7-H3 probability by the B7-H3 marginal, and clip to tile bounds.
8. Patient-weighted ridge regression with direct joint reference, clipped to patient bounds. Fixed predictors are pooled marginals, pooled product, weighted field product, weighted tile product and midpoint. Use ridge alpha 1 after scaling from the training fold only.

This is an inventory of applicable methods retrieved in the search. No claim of a new class of contingency-table estimator.

## Truth, inputs and analysis unit

Use the author-corrected [BRUCE protein cell table and clinical metadata](https://www.bruce.parkerici.org/pages/raw-data-access.html), pinned by the hash and generation in [blind preflight](../output/trackA_bruce_metadata_2026-12-11.json). Include source-diagnosed GBM with confirmed wild-type IDH, panel available, unique patient/FOV/sample join, and at least 100 author-annotated tumor cells with valid coordinates per field. Include both primary and recurrent specimens. Each person contributes one result over all their eligible fields. Keep fields and cells from a person on one side of the split. Pool these sampled fields for the measurement even if a patient has samples from multiple resections. Report cohort-derived, patient-pooled positivity. Do not extrapolate to whole tumors or to future timepoints.

Truth is the proportion jointly positive for the publisher's B7H3_func and EGFR_func in the same MIBI cell among retained tumor-panel cells labelled Tumor in cell_meta_cluster_final_broad. Only binary and jointly valid assay calls enter the denominator. If more than 5% of calls are absent or nonbinary within a field, or under 100 valid cells remain, drop the field. Restrict predictors to denominators and individual positives pooled in tiles. Pair identifiers are unavailable to predictors, although the same acquisition supplies both marginals and the reference.

Tile divisions use a fixed origin in the supplied pixel coordinate system. Try 256, then 512, then 1024 pixels as spatial bin widths. Use the first partition whose non-empty tiles each have at least 25 retained cells. If no grid qualifies, use the whole field. This avoids singleton tiles revealing molecular pairing. A patient is a complete loss if every eligible field fails.

## Candidate model and development

Estimate an odds ratio per tile using a regularized supervised likelihood on the four joint cell counts. The linear log odds ratio uses an intercept, the tile-minus-field contrast for each of the two marginals, and a log relative tile-count feature. Coefficients are fitted from development only with fixed L2 regularization on slopes. Convert the estimated odds ratio to a feasible joint proportion using the known margins and average predicted joint counts across tiles for each patient. This tests whether spatial deviations in marginal prevalence predict residual within-tile association beyond a shared odds ratio.

Before fitting the candidate, compute leave-one-patient-out errors for all eight comparators. Stop if the strongest mean absolute error is under 0.02 (two percentage points). If it clears, run the candidate using the same folds. Proceed to lock only if the candidate wins by more than 0.01 absolute fraction on a majority of development patients against every comparator and reduces mean absolute error by at least 0.01 against each. Drop the candidate if either gate fails. Development outcomes cannot be used to reset the test or alter the thresholds.

## Split, power and pass rule

The outcome-blind [preflight](../output/trackA_bruce_metadata_2026-12-11.json) verifies 41 patients with eligible fields, 10 development and 31 test. Membership is the fixed salted SHA-256 order defined by the preflight code, with the first 10 outcome-blind QC-eligible patients in development. The first metadata-only draft used 12 development patients and would have left 29 test patients after QC. The final allocation was fixed without opening either marker. No replacements if subsequent assay QC drops patients. Fewer than 30 test patients is an ineligible test.

The design threshold and exact binomial power are computed in [power output](../output/trackA_bruce_power_2026-12-11.json). Each comparison tests whether the probability of a patient-level improvement greater than one percentage point exceeds one half. Ties and improvements at or below the margin are non-wins. Require one-sided exact p ≤ 0.05 against every comparator. This intersection–union criterion controls the false positive rate for the claim of beating all baselines. Report mean absolute error and require a reduction of at least 0.01 against every comparator. Use an equal patient weight. No model fitting on test. For a two-point planning alternative, assume each win saves 0.03 and each non-win loses 0.005. The critical number of wins then implies a mean gain above 0.01. At an assumed 0.85 win probability against each comparator, the union bound gives at least 0.968 full-gate power with 31 patients, even with dependent comparator results. These are design assumptions, not measured effects. It has low power for a small gain. The dev screen is the check on actual room. The site mixture and lack of a second assay cohort are major limitations.

Commit and push this gate before opening any new protein values. After development, commit and push the code and fitted parameters before a single run on test. No rerun for tuning. If the gate fails, log the evidence and return to the candidate ledger.