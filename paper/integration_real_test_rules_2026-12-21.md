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

## Note 2026-12-21 (e): final design, written before the rehearsal gate and before any survival data
The new-method search failed its last lock (`paper/integration_gap_try_lock_2026-12-21.md`). So this test asks a smaller question.

**Question:** with real survival, does choosing which 100 patients to check get closer to the WGS answer than methods that do
not choose patients? A pass is evidence for a published idea (Tao, Zeng and Lin 2020). It is not a new method.

- **Primary method:** `impact_seq_100`. 30 random checks, then 70 chosen in 4 rounds by o(1-o) * M^2, then the raw-signal
  two-phase likelihood. The per-patient form, the rounds and the code are ours; the idea is theirs.
- **Reported, no pass or fail:** `info_100` (our rule), `tao_100` (strata form, our code), `unsure_100` (chosen by label doubt only).
- **Rivals for rules 1 to 3:** naive, logF22, rc, mcsimex, random_100 (same likelihood, random checks), rake, valonly.
- **The 200 repeats:** each repeat is one random order of the patients. The first 30 are the pilot for the choice methods. The
  first 100 are the random checks for the other methods. The same order is used for every method.
- **Rule 1:** the primary method has a lower mean distance over the 200 repeats than every rival.
- **Rule 2 (CHANGED):** in at least 90% of 500 patient bootstraps, the primary method has a lower mean distance than the best rival
  from rule 1. Each bootstrap now averages 4 random orders. The old rule used one order.
- **Rule 3:** rule 1 also holds when the purity-free WGS rule (raw log2 below -1) is used both for the checks and for the reference.
- PASS needs all three. The stop rule (25 losses, 60 deaths) is unchanged.

**Why rule 2 changed.** The first rehearsal (`output/integration_real_test_rehearsal_dev_v1_2026-12-21.json`, simulated survival)
passed the old rule 2 in 0 of 24 worlds. The old rule mixed in the luck of one random order, and `unsure_100` was a
rival. The old test could not pass. Both changes make a pass easier. They were made before any survival was opened. Because
`unsure_100` is no longer a rival, a pass does not show that the residual part of the choice helps.

**Rehearsal gate** (`src/integration_real_test.py rehearse gate`; simulated survival; 24 worlds for each log HR 0.5, 1.0, 1.5; seeds
8_600_000_000+; one run). The loss goes together with IDH-wildtype, grade 3 and age (assumed strengths). All must hold:
1. the primary method has the lowest average distance against the rivals;
2. it is never more than 5% worse than naive in any cell;
3. it is closer than naive in at least 75% of worlds at log HR 1.0;
4. it passes rules 1 to 3 together in at least 50% of worlds;
5. a second random choice, put in the place of the primary method, passes in at most 10% of worlds.
If 4 or 5 fails, the real result is descriptive only and is not called a pass or a fail.

**Data opened after the user's OK:** cBioPortal `lgg_tcga_pan_can_atlas_2018`, five fields: OS_MONTHS, OS_STATUS, AGE, SUBTYPE
(for IDH), GRADE. The field names were checked. No patient values were read. The script refuses to download without a line
in this file that records the user's OK.

## Note 2026-12-21 (f): second rehearsal, and the lock before the gate
Note (e) was written before this second development rehearsal finished. Result (`output/integration_real_test_rehearsal_dev_v2_2026-12-21.json`,
simulated survival, 8 worlds per cell): the primary method passed all three rules in 25% of worlds (6 of 24), a second random
choice in 0%. So gate item 4 (50%) may fail. **No rule and no gate limit is changed.**
Only the rehearsal is made closer to the real test: 30 random orders for the cheap methods (it was 6; the real test uses 200).
MC-SIMEX, raking, validation-only, `tao_100`, `unsure_100` and `info_100` keep 6. The bootstraps now include logF22 and rc.
The rehearsal still has fewer orders and only 20 bootstraps, so its pass rate is rough.
The gate runs once, after this note is pushed.

## Note 2026-12-21 (g): rehearsal gate result: FAIL on item 4, so the real result is descriptive only
`output/integration_real_test_rehearsal_gate_2026-12-21.json` (local only; simulated survival; 72 worlds). Items 1, 2, 3 and 5 hold. Item 4
fails: the primary method passes all three rules in 32% of worlds (needed 50%). By note (e), a real run gives numbers but
is not called a pass or a fail. No rule is changed. LGG survival is still closed and needs the user's OK.

## Note (h): survival opened
USER OK TO OPEN LGG SURVIVAL: 2026-12-21 (user reply in chat: "Yes, run it once"). One run. Descriptive only, by note (g).

## Note 2026-12-22 (i): the one real run is done; the data are spent
Output `output/integration_real_test_2026-12-21.json` (local only). Descriptive only, by note (g): not a pass and not a fail. For the
record, the rules gave: rule 1 held, rule 2 did not (88.4%, limit 90%), rule 3 did not (naive was closer with the raw log2 rule).
Do not tune on this survival data and do not use it as a fresh test again. Details are in `paper/integration_test_ledger.md`.
