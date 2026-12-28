# Track B range forecast: comparison plan (2026-12-28)

Label: DEVELOPMENT ONLY, SPENT COHORTS. A pass here is not a confirmation. Written and pushed before any method below was scored.

## What was already seen
The interval reframe of 2026-12-28 (constant-width ranges), and a diagnostic on the same six cohorts: errors are much wider for small tumors (5% to 95% range about -4.8 to +4.0 in the smallest fifth, -2.0 to +1.6 in the middle fifth), and the lower tail grows with the gap between scans. The candidate was designed after seeing this. Its scores here are therefore optimistic.

## Data
1,271 pairs, 623 patients, six cohorts: `output/track_b_code_audit_20261114/pooled4_pairs.csv`, `output/track_b_vig_cfb_waw_20261115/test_pairs.csv`. Inputs: y_in, dt_days. Target y_out = log(core + 1). No filtering. Leave one cohort out. Each training patient has total weight 1.

## Output of every method
19 quantiles (0.05 to 0.95). Sorted, and floored at 0. The 90% range is the 0.05 to 0.95 quantiles.

## Existing methods (comparators)
1. CONST: carry-forward + pooled error quantiles (CF-b).
2. GAUSS: carry-forward + Gaussian, sd rising with sqrt(gap) (CF-c).
3. MOND: error quantiles inside size fifths (Mondrian conformal).
4. LQR: linear quantile regression on y_in, log gap.
5. GBQ: gradient-boosted quantile regression.
6. QRF: quantile regression forest.
7. CQR: LQR + conformal correction from held-out source cohorts.
8. HCP: carry-forward error quantiles with each source cohort weighted equally (hierarchical conformal for a new group).
9. LOCAL: kernel-weighted error quantiles near the test point (localized conformal).
10. TLS: Student-t location-scale regression.
These are own implementations of the published ideas, not the authors' code. Full papers were not all read.

## Candidate
EMP (event mixture, pooled over cohorts). Next log size is a mixture of (a) steady change, with spread = growth spread rising with the gap plus an outlining-error term that shrinks as V^(-1/3), and (b) a response/removal event with a logistic chance in gap and size. Sizes at or below log value 2 are treated as "at or below the detection limit". Parameters are fitted per source cohort with shrinkage to the global fit (fixed prior sd 0.5). A new cohort gets the equal mixture of the source-cohort predictions.
Ablation: EMG (same, one global fit). No other variant will be added in this run.

## Scores
Primary: mean pinball loss x 2 over 19 quantiles, averaged per patient first. Secondary: 90% interval score, coverage, width.
Bootstrap: patients within cohort, 10,000 resamples, seed 20261229, 95% interval on EMP minus comparator.

## Gate (both needed)
A. EMP beats all ten comparators on the primary score, upper 95% limit < 0 for each.
B. EMP patient-mean coverage is 0.85 to 0.97 in CFB, LUMIERE, MU, UCSF, and 0.80 to 1.00 in the two small cohorts, UCSD and WAW.
Fail on either = the gate fails. Everything is reported.
