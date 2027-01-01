# Track C solve gate: RNA-based MGMT promoter caller that accounts for non-tumour cells (2026-12-11)

Written before any expression-vs-MGMT data were opened. Candidate C2 of `paper/trackC_question_search_2026-12-11.md`.

## Problem
Many GBM cohorts have RNA but no MGMT promoter result (RNA-only public sets, cell lines, single-cell studies, failed assays). People use bulk MGMT mRNA as a proxy. It disagrees with the promoter assay in about 15% of tumours (Everhard 2009). One likely cause: non-tumour cells in the sample (microglia, macrophages, oligodendrocytes, neurons, endothelium) have an unmethylated MGMT promoter and express MGMT, so a methylated tumour with low purity looks "MGMT high". Question: does a caller that models the non-tumour share of MGMT signal call promoter status from RNA better than every existing RNA approach, on a held-out cohort?

## Prior art (every existing method that takes RNA input)
1. MGMT mRNA alone (Everhard 2009; Kreth 2011; Uno 2011). -> B1.
2. Ten-gene MGMT methylation classifier, Zhang & Zhu 2019 (PMC6313003): genes ARHGAP21, CECR2, ENSA, GPATCH8, KIAA1109, MGMT, PCDHB13, SELENOM (SELM), SPAG9, WDR6; difference-index score PS. -> B2 (retrained on dev, their formula).
3. Generic whole-transcriptome ML (elastic-net logistic), the usual approach in MGMT-signature papers. -> B3.
4. MGMT plus a tumour-purity covariate (purity-aware; motivated by Zhang C 2017 PMID 28148826). -> B4.
5. MGMT plus cell-type marker scores in plain logistic regression (the strongest simple competitor to our idea). -> B5.
Not RNA input, so not baselines: MGMT-STP27 (methylation arrays), MRI and H&E predictors.
Search scope and limits: Firecrawl research index, web, code index; this session. Non-indexed and non-English papers not checked (UNVERIFIED).

## Truth label
CGGA `MGMTp_methylation_status` (methylated / un-methylated; pyrosequencing per CGGA). One meaning: promoter-methylation assay result. Known weakness: assay cutoff and assay noise; no second assay available.

## Data and n
- Population: CGGA WHO grade IV tumours with RNA-seq and a non-missing MGMT label. Primary and recurrent both included; IDH status not filtered (primary analysis). Secondary: primary, IDH-wildtype only.
- Dev: CGGA mRNAseq_693 batch. Test: CGGA mRNAseq_325 batch (separate sequencing batch). Any CGGA_ID present in both batches is dropped from test.
- n is not counted yet (counting labels was held until this file is committed). Published CGGA counts suggest about 130-140 GBM in the 325 batch and about 250 in the 693 batch (UNVERIFIED).
- Minimum test size: n >= 80 and >= 25 per class, else BLOCKED (no test run).
- History: CGGA MGMT labels were used before in survival-only scripts (`src/90_cgga_validation.py`, `src/118_cgga_adjusted_age_mgmt.py`). No script in `src/` has related expression to MGMT status in CGGA (grep 2026-12-11). So the test question is untouched.

## Power
`src/trackC_mgmt_power.py` -> `output/trackC_mgmt_rna_gate/power.json` (simulation, binormal scores, paired DeLong one-sided alpha 0.05, prevalence 0.45, 1000 reps):
- n = 130, AUC 0.80 -> 0.87: power 0.65 (r = 0.6) to 0.87 (r = 0.8).
- n = 130, AUC 0.80 -> 0.85: power 0.41 to 0.64.
- n = 100, AUC 0.80 -> 0.90: power 0.86 to 0.97.
So the test CAN pass if the true gain is about 0.07 AUC or more. A gain near 0.05 is underpowered. This is why the dev go/no-go below exists.

## Baselines
B1-B5 above. All fitted on dev only. Same features, same patients, same score on test.

## Dev rules (Step 5)
- Dev = 693 batch only. 5-fold stratified CV repeated 10 times, fixed seed.
- Run B1-B5 first, then the method. Method family: a two-part model where observed MGMT = tumour MGMT (depends on promoter status) + non-tumour MGMT (proportional to marker-gene scores of non-tumour cell types), giving a likelihood ratio for status. Free choices (marker sets, transform, priors) are settled in dev only.
- Primary comparator = the baseline with the highest dev CV AUC. Frozen in the prereg.
- GO/NO-GO: test is run only if dev CV AUC(method) - AUC(primary comparator) >= 0.05. Otherwise: logged as a dev-stage fail, no test spent, move to the next candidate.

## Lock (Step 6)
Before the test: commit `paper/trackC_mgmt_prereg_<date>.md` with the frozen method, frozen baselines, comparator, code hash. Run the test once. No retuning after.

## Pass rule (test set, run once)
PASS if all hold:
1. AUC(method) - AUC(primary comparator) > 0 with paired DeLong one-sided p < 0.05.
2. Point AUC(method) >= point AUC of every other baseline.
3. Calibration slope of the method on test in [0.7, 1.3] (the method must be usable as a probability).
Otherwise FAIL. Report all numbers either way.

## Output for other tracks (if pass)
`output/trackC_mgmt_rna/caller_params.json` + per-sample calls, usable by Track A on RNA-only cohorts.

## Run note, 2026-12-31 (written before any real-label AUC was seen)
Vihan approved the development check on the 693 batch ("Yes, MGMT from RNA", 17:35 UTC). No test is approved.
- **No change to the model, baselines, CV or go/no-go rule.** The 2,000-gene elastic net and 5-fold x 10 repeats are kept. A lighter version was tried only for speed, on shuffled labels, with no AUC printed. It was not needed: one full repeat took 148 s and memory was enough.
- Code changes: the elastic-net input is stored as 32-bit numbers, the data folder can be set with `CGGA_DIR`, and the output adds a paired split summary and the planned secondary group (primary, IDH-wildtype). The solver can stop at its iteration limit before full convergence in some fits.
- Labelled WHO IV tumours with RNA in the 693 batch: 199. This is fewer than the 250 guessed above.
- The 693 and 325 batches share no sample ID. Only the header line of the 325 expression file was read. This does not rule out one patient having two different IDs.
- The Zhang ten-gene baseline is retrained on 693, as planned.

## Closed, 2027-01-01
Development said no-go on both sets, so no test was run and CGGA 325 stays unopened.
- CGGA 693: best method +0.035 over the best baseline, below the +0.05 rule. Every method was near chance, and the labels look unreliable ([result](trackA_mgmt_dev_result_2026-12-31.md)).
- TCGA-GBM with STP27 array labels: the mixture model scored 0.917, below MGMT plus cell markers at 0.941 (`output/trackA_mgmt_tcga_dev.json`).

The idea is closed. Vihan chose to finish Track A with the CPTAC CDKN2A result ([main result](trackA_main_result_2027-01-01.md)).
