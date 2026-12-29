# A23-T result · frozen CDKN2A triage rule on TCGA-GBM: FAILED (2026-12-29)

One locked run. Rules: [prereg](trackA_tcga_transfer_prereg_LOCKED_2026-12-28.md) (with Amendments 1 and 2). Lock `c40b232`, start marker `34350f2`, results `f21bba7`. Data: [aggregate.json](../output/trackA_tcga_transfer/aggregate.json), [predicted.json](../output/trackA_tcga_transfer/predicted.json). **TCGA-GBM is now spent for this rule. Do not rerun or retune.**

## Verdict
The frozen rule caught **75 of 91** whole-gene CDKN2A losses (recall 0.824) while sending 88 of 172 patients (0.512) to DNA testing first. The pass rule needed recall ≥ 0.85, so the test **fails**. It was 3 patients short (78 needed). Every other mark was met: lower 95% bound on recall 0.745 (≥ 0.70), referrals 0.512 (≤ 0.80), recall minus referral 0.313 (≥ 0.15), and enrichment over random order p = 2.9e-19.

The cohort had 172 eligible patients: 91 with loss and 81 without (43 two-copy, 22 one-copy, 16 other retained). There were no mixed calls, no DNA exclusions and no RNA failures.

## All methods at their frozen discovery cutoffs (descriptive only)
Sorted by Brier score (lower is better). Losses found and patients referred use each method's buffered cutoff.

| Method | Brier | AUC | Losses found | Referred |
|---|---:|---:|---:|---:|
| nonlocal | 0.079 | 0.962 | 72/91 | 79/172 |
| no_context | 0.080 | 0.960 | 82/91 | 89/172 |
| locus_only | 0.086 | 0.946 | 86/91 | 98/172 |
| trio | 0.087 | 0.949 | 87/91 | 101/172 |
| genome | 0.091 | 0.939 | 81/91 | 96/172 |
| cnvkit | 0.117 | 0.917 | 85/91 | 110/172 |
| no_flank | 0.119 | 0.926 | 87/91 | 106/172 |
| single | 0.120 | 0.908 | 68/91 | 78/172 |
| constrained | 0.120 | 0.923 | 75/91 | 88/172 |
| unrestricted | 0.120 | 0.923 | 75/91 | 88/172 |
| cnape | 0.122 | 0.972 | 89/91 | 113/172 |
| split | 0.130 | 0.917 | 72/91 | 83/172 |
| rcane | 0.131 | 0.940 | 90/91 | 126/172 |
| copykat | 0.235 | 0.740 | 86/91 | 145/172 |
| prevalence | 0.249 | 0.500 | 0/91 | 0/172 |

The primary rule is `constrained`. RCANE is unfair here because it was trained on TCGA. CNAPE is a CPTAC-only refit of CNAPE's gene map. Several simpler or rival rules found more losses. That is descriptive. None can be picked now and called a pass, because TCGA is spent.

## Calibration
The scores are too extreme. In the lowest bin, the mean prediction was 0.019 and 0.067 of patients had loss (60 patients). In the top bin, the mean prediction was 0.965 and 0.871 had loss (85 patients). Weighted absolute gap 0.090 ([aggregate.json](../output/trackA_tcga_transfer/aggregate.json), `methods.constrained.calibration`). This matches the over-prediction seen on CPTAC.

Logistic recalibration on logit(score), using the estimator from `src/trackA_cdkn2a_handoff.py`: intercept -0.03 (Wald 95% -0.49 to 0.43), slope 0.46 (0.32 to 0.61). This was computed after the run from the saved predictions on the PC. It is not in aggregate.json, and no script or output file for it is committed.

## Exploratory clue (post hoc, untested)
Misses were concentrated by RNA workflow build. Build `5d8c131bb`: 19 of 32 losses found (n 59). Build `9aaeecd`: 56 of 59 found (n 113) (`stratified_sensitivity`). This was noticed after the result and needs fresh data to test.

## Weak points
1. **Reference changed.** DNA truth here is ASCAT3 on SNP6 arrays, not AscatNGS WGS as in A23. Part of the miss could come from the reference.
2. **Not untouched for CDKN2A.** Other tracks had already looked at TCGA CDKN2A DNA, and at single-gene RNA vs WGS. The rule was frozen before that and nothing in it changed.
3. **Amendments before opening.** Amendment 1 rebuilt `mixtools.dll` (CopyKAT rival only; Vihan approved it in this thread, 2026-12-29 03:53 UTC). Amendment 2 writes "none" for the blank DNA workflow version, which feeds only the stratified table. Vihan approved it before the lock by typing "ok" in the session on the PC, in direct reply to the question that proposed the fix and the run (about 04:00 to 04:03 UTC). That reply is not in the project thread. Vihan also said yes in the project thread after the run (04:55 UTC). Neither amendment touches the primary rule.
4. **Not done.** The planned sensitivity check on patients with known pretreatment status was not run, because the runner has no field for it.
5. **Stale text.** The `limits` line in aggregate.json ("One operational WGS call. Same CPTAC/GDC program.") was carried over from A23 and is wrong for TCGA.
6. **Not a new method.** The uniqueness rule is not met.

## What this means for Track A
The CPTAC pass (29/30) did not fully hold up on an outside cohort. Ranking still works far better than random, but recall at the frozen cutoff fell below the pre-set bar. The rule's high cutoff and extreme scores look like the likely cause. That's a guess for a new question on fresh data. It isn't a fix to apply here.
