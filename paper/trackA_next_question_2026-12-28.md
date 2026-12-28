# Track A: next question, chosen without waiting on anyone · 2026-12-28

Read-only review. No data opened, no rule changed.

## Correction to this morning's status note
A23 did not end at the 12-12 feasibility stop. The redesigned A23-R ran once on 2026-12-13 and **passed its triage rule**: on CPTAC PDC000446 the frozen rule sent 37 of 62 specimens first and caught 29 of 30 whole-gene CDKN2A losses (recall 96.7%, 95% CI 82.8-99.9%; enrichment p 2.2e-9) ([result](trackA_a23_result_2026-12-13.md), [handoff](trackA_HANDOFF_2026-12-13.md)). The incremental claim (new split model beats all rivals) **failed**. On the same test, CDKN2A alone (Brier 0.081) and the genome-wide elastic net (0.067) were better calibrated than the frozen rule (0.153) ([benchmarks](../output/trackA_a23_benchmarks.md)).

## Recommendation: one locked transfer test of the frozen rule on TCGA-GBM
- **Question.** Does the frozen 2026-12-13 rule, unchanged, still catch whole-gene CDKN2A loss at its frozen cutoff in a different site, era and DNA platform?
- **Why it beats GLASS.** No reply needed. TCGA RNA on GDC is STAR, unstranded, GENCODE v36, which is the scorer's exact input, so there's no kallisto problem. GDC gene-level ASCAT3 calls are integer copy numbers with min/max, so the A23 endpoint carries over with no per-sample relative cutoff. It also has more patients. Estimate, not yet counted: about 150 primary IDH-wt cases with both files, roughly half with loss. A metadata-only GDC count is the first step.
- **Why it beats only writing up.** Track A's one passing result has as its main weakness that both cohorts come from CPTAC with shared GDC processing. This test addresses that weakness directly. A fail would be reported as it stands.

## Weak points (state them beside any result)
1. **Not untouched for CDKN2A.** Other tracks already read TCGA-GBM CDKN2A DNA calls (Track C survival work) and compared single-gene CDKN2A RNA (cBioPortal RSEM) to WGS loss (`src/integration_rna_survival_feasibility.py`, `src/integration_wgs_cdkn2a.py`). The Track A rule and cutoff were frozen on 12-13, before that use, and nothing about them can change. The decision to run this test is still made knowing that CDKN2A RNA separates loss in TCGA.
2. **Different DNA reference.** ASCAT3 runs on SNP6 arrays, not AscatNGS WGS. That makes this a transfer test of both the cohort and the reference, not a replication.
3. **Not a new method.** RNA prediction of CDKN2A loss is published (CNAPE, RCANE and others). This does not meet the uniqueness rule. RCANE was trained on TCGA, so it can't be a fair rival here. CNAPE's training data must be checked first.
4. **Calibration risk.** The frozen rule over-predicted on CPTAC (slope 0.41), so a calibration fail is plausible.

## Alternatives checked
- GLASS: four open gates, and RNA is kallisto, not STAR. The forum question stays posted, and an answer would be a bonus.
- HCMI-CMDC: at most 21 pairs ([GDC refresh](trackA_gdc_refresh_2026-12-22.md)).
- G-SAM: controlled access, hg19 stranded RNA, needs a reply ([preflight](trackA_gsam_preflight_2026-12-19.md)).
- Broad new-question searches A01-A18 (12-11) closed every candidate on prior art, patient count or saturated baselines ([ledger](trackA_restart_candidates_2026-12-11.md)).

## Steps before any outcome is read
1. Run a metadata-only GDC count of TCGA-GBM primary, IDH-wt cases with one STAR counts file and one ASCAT3 gene-level file from the same sample. Read no values.
2. Lock the rules: the frozen scorer and cutoff exactly as at `0632b26`, the A23-R primary pass rule, the minimum of 50 cases and 15 per class, rivals that can run fairly, and a single-use guard. Push before downloading any values.
3. Run once and report it either way.

## Step 1 done: GDC metadata count (no values read)
Count (JSON kept outside git because LFS upload is blocked from the cloud machine; copy in the project files as trackA/trackA_tcga_count_2026-12-28.json): 264 TCGA-GBM primary tumor samples have both a STAR counts file and an ASCAT3 gene-level file from the same sample, and 185 of them have a single RNA file. Only 5 have AscatNGS WGS, so the reference has to be ASCAT3. Still to apply before lock: the IDH-wildtype filter, a pretreatment check, a fixed rule for samples with more than one RNA file, and no overlap with CPTAC. Even with heavy losses the count stays well above the minimum of 50.
