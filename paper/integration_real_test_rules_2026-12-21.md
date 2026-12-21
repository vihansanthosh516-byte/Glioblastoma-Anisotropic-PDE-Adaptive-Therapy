# Rules for the real-data test (2026-12-21)

**Status: rules fixed. The test must NOT be run yet.** The method slot is empty (see "Gate"). No LGG survival data were
downloaded or read when these rules were written. Any later change goes in a dated note, before survival is opened.

## Question
A lab call for CDKN2A loss has errors. Does our method, given only the noisy call, get closer to the answer from the
better call (WGS) than every existing method does, in the same real patients with real survival?

## Why LGG and not GBM
Simulated outcomes, `output/integration_real_test_power_2026-12-21.json` (80 runs per cell, SE of a share about 0.05):
- GBM: naive is already close (mean distance 0.059 to 0.076 in log HR). No method separates from it. Earlier work in this
  repo also opened TCGA-GBM outcomes. GBM is descriptive only.
- LGG: the loss is rare (45 of 421 WGS samples with known purity), so false calls hurt more. If Sp is 0.912, MC-SIMEX is
  closer than naive in 92% (log HR 1.0) and 95% (1.5) of runs. If Sp is 0.985, only 54% and 55%.
- **Our current v10 blend would probably fail.** For log HR 1.0 and 1.5 it beats naive in 41% to 62% of runs at Sp 0.912,
  and in 2% to 12% at Sp 0.96 or higher. It shrinks strong effects (bug doc N7).

## Data
- Patients: TCGA-LGG primary tumors with WGS, a GISTIC call from the same sample vial, known purity and ploidy, survival
  time above 0, and complete age, grade and IDH status. One sample per patient (first barcode in sort order).
- Better label (reference): WGS tumor copy number below 0.5, exactly as `src/integration_wgs_cdkn2a.py`.
- Noisy label: GISTIC -2.
- Endpoint: overall survival, so there is no false-progression term (p_fp = 0 for every method).
- Covariates in every model: age (standardised), grade 3 vs 2, IDH-wildtype.
- Planned source for GISTIC, survival and covariates: cBioPortal `lgg_tcga_pan_can_atlas_2018`. Not yet checked.
- Stop rule: with fewer than 25 WGS losses or fewer than 60 deaths, the result is descriptive only.

## What each method gets
- The noisy label, survival, and covariates.
- Se and Sp from a random 100-patient validation subset (Beta(1,1) posterior means). The same subset for every method.
- This is repeated for 200 random subsets (seed 7_600_000_000). A failed fit counts as the distance of the naive method
  or its own worst successful distance, whichever is larger.

## Methods
- Ours: one frozen method that passed the gate.
- Rivals: naive Cox, MC-SIMEX, regression calibration (rc), logF22, generalized raking, validation-only Cox.
- rc and logF22 are our own code. No outside package is installed (bug doc I-11).

## Score
Reference = Cox log HR with the WGS label, all patients. Distance = |method log HR - reference log HR|, averaged over the
200 subsets.

## PASS needs all three
1. Ours has the smallest mean distance of all methods.
2. In 500 patient bootstrap samples (seed 7_700_000_000, one new subset each, reference refitted), ours is closer than
   the best rival from rule 1 in at least 90%.
3. Rule 1 also holds with the purity-free WGS rule (raw log2 below -1).

Rule 1 alone is "leaning", not a pass: with nine methods in the simulation, being closest by luck is common.

## Gate: before any LGG survival data are opened
1. Labels only: measure GISTIC Se and Sp against WGS in LGG.
2. Freeze a candidate. Simulate with that Se/Sp, the real counts, log HR 0.5, 1.0 and 1.5, at least 200 runs per cell and
   new seeds. The candidate must have the lowest mean distance averaged over the three cells, must never be more than 5%
   worse than naive in any cell, and must be closer than naive in at least 75% of runs at log HR 1.0.
3. Do a full prior-art search on the candidate and write what stays unverified.
4. Commit and push the script and the frozen candidate.
If no candidate passes, LGG survival stays closed.

## Weakest points
- One data set gives one answer. A pass is evidence, not proof.
- WGS is not FISH. Its purity input comes from array data.
- TCGA-LGG survival and CDKN2A are widely published. "Fresh" means not used in this repo, found by text search only.
- The simulation assumes Se 0.923 (the GBM value) and label errors unrelated to purity. LGG values are not measured yet.
- Prior ledger score is 2 passes and 8 fails. A pass here must be reported with all of them.

## Note 2026-12-21 (a): gate step 1 is done
Measured GISTIC error in LGG: Se 0.844, Sp 0.979 (`output/integration_lgg_labels_2026-12-21.json`). GISTIC IDs in cBioPortal
do not name the vial. The array vial comes from the ABSOLUTE table, and must equal the WGS vial. The primary set has 421
patients and 45 WGS losses, before the survival and covariate filters. No rule is changed. LGG survival is still closed.

## Note 2026-12-21 (b): candidate frozen before its gate run
Candidate `signal_val` (`src/integration_pavl.py`): a three-class normal mixture on the raw array log2 signal, fitted on all
patients with the 100 checked labels fixed, then a latent-label hazard model with the checked labels known and a
logF(2,2) penalty. Development used seeds 7_800_000_000+ and the TCGA-LGG label records
(`output/integration_pavl_dev_2026-12-21.json`, `output/integration_pavl_labelcheck_2026-12-21.json`). A purity version and a
GBM-trained version were tried and dropped. The gate uses new seeds (7_900_000_000+), 240 runs per cell, all rivals, one run.
The gate rules are not changed. In development the candidate was closer than naive in 70% of runs at log HR 1.0, so rule
"75%" may fail. The gate resamples the same 421 label records that development used, so it is not fresh for label errors.

## Note 2026-12-21 (c): second candidate frozen before its gate run
`signal_val` failed its gate (see the ledger). New candidate `impact_100_call` (`src/integration_target_check.py`): check 30 random
patients, then the 70 patients with the largest o(1-o) * M^2 (o = P(loss | raw signal), M = martingale residual of a Cox
model without the label); then the two-phase likelihood with the yes/no call and the checked labels.
- Clarified before the run: gate rule 1 compares the candidate with methods that do not use its choice rule. Sibling versions
  (names starting `impact_`) are reported but do not decide. Rules 2 and 3 are unchanged.
- Changed design: the candidate chooses its 100 patients, and the choice uses survival. Rivals get a random 100 or the
  "unsure" choice. The number of costly checks is equal.
- Development seeds 8_100_000_000+; gate seeds 8_200_000_000+; 240 runs per cell; one run.
- Not a new idea in general: Tao, Zeng and Lin 2020 (optimal two-phase designs), Han 2020 (survival), Zrnic and Candes 2024.
- This is the second gate try. The same 421 label records were used in development.

## Note 2026-12-21 (d): gate status
`impact_100_call` passed gate rule set 2 (simulation). Gate step 3 is only partly done: abstracts were read, not full papers.
Before survival is opened: finish step 3, and write how the 200 repeats work for this design (200 random pilots of 30).
