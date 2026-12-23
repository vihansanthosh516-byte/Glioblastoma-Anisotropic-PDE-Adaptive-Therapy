# Integration: third test of our correction, in REAL new labs (rules locked before any new-lab data was seen, 2026-12-22)

**SURVIVAL IS SIMULATED. The patients, RNA, DNA calls, age, grade, IDH and the lab difference are real.** A pass is not evidence on real survival.

**History.** Test 1 failed (tie). Test 2 failed (won on known lab changes, tied on new kinds; `paper/integration_rna_rivals2_rules_2026-12-22.md`).
That design is closed. This is a different design: new patients from other labs, and no invented lab change.

**Method (`blend`).** Average of two estimates: the robust joint fit (`flex`, unchanged) and the standard latent-label EM on standardized RNA. Reason: their biases differ.
Practice on 2,000 random lab changes (TCGA only): 10.1% (7.8 to 12.2) below the best simple method in the checking half (`output/integration_rna_wide_practice_2026-12-22.json`).
It is partly a standard method. No novelty is claimed.

**Data.** Source: 504 TCGA patients. New labs: GLASS (no TCGA patients) and CPTAC GBM, from cBioPortal (`src/integration_rna_newlab_fetch.py`). One sample per patient, first by sample name.
Loss = deep-deletion call (-2). Patients without age, grade or IDH are left out. No survival field is requested. The site was down when this was written.
**Test.** `src/integration_rna_newlab_test.py test`: log HR 0, 0.3, 0.6, 1.0, 1.3; every patient once, or 500 drawn with replacement; 200 survival draws per cell; seeds 8_920_000_000 on. One run.
**Before the test, allowed:** mode `check` (counts, RNA range, missing values) and fixes to field reading only. The method may not change.

**PASS needs all:**
1. over both labs, mean error below every simple method (source only, RNA cutoff, regression calibration, EM on raw RNA, EM on standardized RNA, average of the two EMs), 95% intervals above 0;
2. at least 5% below the best of them;
3. in each lab, not above that best one;
4. with true log HR 0, mean bias at most 0.10 in every cell.

**Weak points known now.**
- Two labs are only two draws. In practice with 48 pretend labs, `blend` had the lowest error for 70% of lab pairs (`output/integration_rna_newlab_power_2026-12-22.json`).
  So a pass can be luck and a fail can be bad luck. The intervals cover survival draws only, not the choice of labs.
- The DNA calls are not one uniform WGS test, and in TCGA the loss rule is different (WGS copies below 0.5).
- CPTAC and GLASS were used in this project before for other questions; the CDKN2A RNA and DNA link in CPTAC has been seen by Track A. Neither was used to build this method.
- VIBP and CNVassoc are not rerun here; they lost clearly to the simple methods in tests 1 and 2.
