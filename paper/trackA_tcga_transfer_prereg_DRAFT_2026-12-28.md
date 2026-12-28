# A23-T · Transfer test of the frozen CDKN2A triage rule on TCGA-GBM (DRAFT, not locked)

Status: draft for Vihan's review. Nothing downloaded except GDC file metadata ([note](trackA_next_question_2026-12-28.md)). The lock happens only when this file is renamed `_LOCKED`, the runner and manifest are committed, and both are pushed. Then one run follows.

## Question
Does the A23-R rule, frozen on 2026-12-13 (policy `constrained`, cutoff 0.7161378702752363, release lock SHA-256 `9a739cf8…`), unchanged, still send most whole-gene CDKN2A losses to DNA testing first, in a different cohort, collection era and DNA platform? Nothing is refit, recalibrated or re-thresholded.

## Cohort (metadata only, fixed before any value is read)
1. TCGA-GBM sample type Primary Tumor.
2. Exactly one GDC `STAR - Counts` file and exactly one `ASCAT3` Gene Level Copy Number file, both from the same 16-character sample barcode. Samples with more than one RNA or DNA file are excluded, as A23 did with ambiguous pairs. This leaves at most 185 samples.
3. IDH-wildtype: no IDH1 R132 or IDH2 R172 mutation in GDC open somatic mutation data. Cases with no mutation calls are excluded, not assumed wild-type.
4. Pretreatment: read `prior_treatment` only from the diagnosis record with `classification_of_tumor` = primary, and exclude the case if it is Yes. GDC also lists progression and recurrence records with Yes, but those describe later disease and are ignored. Weak point: this relies on recorded history.
5. Exclude FFPE portions (`is_ffpe` true), because the rule was built on frozen tissue.
6. One sample per patient. Exclude any case that appears in CPTAC PDC000204 or PDC000446.
7. Report the full attrition flow. No exclusion may depend on RNA or copy values.

## DNA reference (A23 rule, platform changed)
Use the unique ENSG00000147889 / CDKN2A row in the ASCAT3 file. The header must equal `gene_id gene_name chromosome start end copy_number min_copy_number max_copy_number`, or the run stops. Positive means min = copy_number = max = 0. Negative means min ≥ 1. Mixed rows, missing rows, duplicate rows, non-integer values and any row with min > copy_number or copy_number > max are excluded and counted. MTAP status is reported descriptively, as in A23.

## RNA input
Use the GDC STAR counts TSV unchanged, passed to `src/trackA_cdkn2a_score.py`. The file must carry the GENCODE v36 tag and pass every check in the scorer. Any rejection is counted as an RNA failure and kept in the workload table.

## Primary pass rule (A23-R primary rule, unchanged)
At least 50 evaluable cases with at least 15 per class, or the result is "not evaluable". Pass requires all of the following:
- recall ≥ 85%
- exact one-sided 95% Clopper-Pearson lower bound on recall ≥ 70%
- referral fraction ≤ 80% of evaluable cases
- recall minus referral fraction ≥ 15 percentage points
- one-sided exact hypergeometric enrichment p ≤ 0.05

Ties go to referral.

## Descriptive only (no claim)
- Brier score, AUC, average precision, and calibration intercept and slope with 95% intervals.
- Every frozen rival in the release, at its frozen discovery cutoffs: prevalence, CDKN2A alone, trio, unrestricted, genome-wide elastic net, CNVkit, CopyKAT, CNAPE, and the split family.
- RCANE is reported but marked unfair, because it was trained on TCGA. CNAPE's published model was trained on 9,740 TCGA samples (PMID 31581092), but the release's CNAPE rival is a glmnet refit on CPTAC discovery that uses only CNAPE's gene map, so it is fair. Say this beside its row.
- Workload over all RNA-scorable samples, including mixed DNA calls, as in the A23 workload audit.
- 5,000 paired bootstrap resamples with the A23 metrics module unchanged (its fixed seed 20261211), percentile intervals.
- Sensitivity analysis restricted to samples with known (not unknown) pretreatment status.

## Metadata flow (2026-12-28, no RNA or copy values read)
There are 185 single-file pairs. No samples were excluded as FFPE, leaving 185. Excluding primary-record prior treatment leaves 183, and all 183 have mutation calls. Removing 11 IDH1 R132 or IDH2 R172 cases leaves **172 eligible patients**, one sample each. CPTAC cases use C3L/C3N IDs, so there is no overlap with TCGA barcodes. Class counts are unknown until the run. IDH hotspot status was read as an eligibility covariate.

## Planning power (simulation, not a forecast)
Under independent binomial draws with 55% prevalence and 185 cases, the chance of meeting the primary rule is 1.00 at the CPTAC operating point (recall 96.7%, 25% of negatives referred), 0.94 at recall 90% with 30% of negatives referred, and 0.52 at recall 85% with 35% referred. This assumes no clustering or drift. The real n after filters is unknown.

## Weak points (to print beside the result)
1. **Not untouched for CDKN2A.** Track C read TCGA-GBM CDKN2A DNA calls, and Integration compared single-gene CDKN2A RNA (cBioPortal RSEM) with WGS loss in TCGA. The rule was frozen before either, and nothing in it can change. The decision to run this test was still made knowing CDKN2A RNA separates loss in TCGA.
2. **Different reference.** ASCAT3 on SNP6 arrays, not AscatNGS WGS. A fail could come from the rule or from the reference.
3. **Not a new method.** The uniqueness rule is not met. Triage against a random order is the only claim.
4. **Calibration.** The rule over-predicted on CPTAC (slope 0.41). A good ranking with poor calibration is a likely outcome and will be reported as such.
5. **Era.** TCGA samples are 2005-2013 frozen tissue. This says nothing about FFPE or clinical use.

## Single use
The runner refuses to overwrite its result file. No rerun or retune after the run. A fail is reported as a fail. A pass supports only "the frozen rule transfers to TCGA-GBM with ASCAT3 calls".

## Before lock (checklist)
- [x] Count the IDH, pretreatment and FFPE filters from metadata only: 172 remain.
- [x] Check CNAPE's training cohorts: TCGA, but the release refit is CPTAC-only.
- [x] Write the manifest builder (`src/trackA_tcga_manifest.py`, 172 pairs, manifest SHA-256 bbe42aff…) and the runner (`src/trackA_tcga_transfer.py`), which reuses the A23 modules unchanged.
- [x] Format preflight on one TCGA-LGG STAR file and one ASCAT3 file (outside the cohort; copy columns dropped unread): GENCODE v36 tag, all model genes, equal annotation, ASCAT3 header and CDKN2A/MTAP coordinates all match. Label and scorer fixtures pass.
- [ ] Run `lock` on the PC, where the A23 cache with R, CNVkit, CopyKAT and RCANE lives. The rivals need it.
- [ ] Commit and push the manifest hash, the runner hash and this file as `_LOCKED`.
- [ ] Get Vihan's go-ahead for the one run.
