# Track C loop 4 — lock DRAFT (written 2026-12-14/15 UTC by the build agent)

**This is not the lock file.** The gate reads only `paper/trackC_lock_2026-12-13.md`, which was written on 2026-12-15 from this draft. That lock file supersedes sections 1-2 and 4 here for status, hashes and deviations. No TCGA outcome column (OS, PFI, their times, vital status, follow-up fields) has been read by any code in this build. CPTAC PDC000446 was not touched.

**Update 2026-12-15.** The user ran the downloads, pre-lock items 1-4 and the D9 export. Section 2 below is the state before that; current counts are in the lock file. Two changes since then:
- the lock gate also accepts a GitHub release-tag URL, and requires `PREREG_TYPE` and `GATE_MODE`;
- a planning-mode gate is allowed when the lock declares it.

New frozen code hash: `b9115ae3d1a12dcb97e43b98200e97482176545cf7225ac6bd5a2fc3a0478ae9`. The per-file SHA-256 values in section 1 are raw build-time bytes and differ after git line-ending conversion. The LF-normalised frozen hash is the one the gate checks.

Plan: `paper/trackC_plan_loop4_2026-12-13.md` (SHA-256 `3015f7b1b713dcb90362db1cd840f3f367a1b68b697e422ce9c8895f1302ecc4`).
F2: `output/integration_feasibility_v2_2026-12-12.json` (SHA-256 `146557a5b09467a63d828810e078b405e55000fc9e5542048701adb8d2408690`, matches the plan's `146557a5…8690`).
Clinical CSV: `data/tcga_gbm_clinical.csv` (SHA-256 `4353360ff0e2e868af15e6e0b8cca8158baff3cb9ed265f4e4c2b83ce0b96e25`). It contains outcome columns; pre-lock code reads only an allowlist (`ALLOWED_CLINICAL_COLUMNS` in `trackC_cdkn2a_common.py`) via `usecols`.

## 1. Code and hashes

| File | Role | SHA-256 |
|---|---|---|
| `src/trackC_cdkn2a_common.py` | constants, label rules, agreement metrics, outcome sealing, lock gate | `fad5056d9bc8260503d412d43a1cd636c562d983f6cbadda5e2e5015122c0f7c` |
| `src/trackC_cdkn2a_stats.py` | Firth Cox, average-HR Cox, PH test, MICE, bootstrap, Holm, TOST, decision rules | `930840c5f92649889d395918c333903c37d366d40612b4ebf94d0a7402db20c4` |
| `src/trackC_cdkn2a_cohort.py` | exposure/covariate frame from caches | `6ed11448a13f13fa53c1cbae0b8b20d10ff6fba4e2ce5a51f77be613e7bc8f9b` |
| `src/trackC_cdkn2a_precision_gate.py` | C1 precision gate (plan s5) | `5dbb7440974b92e5f786e1c8dd463b3855c8fd0cc828a09dffe2814085fe43cc` |
| `src/trackC_cdkn2a_analysis.py` | post-lock C1/C2 analysis + `--synthetic` | `b012e4316ca4b412b71b6d04d893e5715eb2b2fbbd4c27428a1acdc919bbd77d` |
| `src/trackC_cdkn2a_fetch.py` | pre-lock downloads (labels/covariates only) | `0e7b0dd09c99bfacaff4c0a80f82c33e5a628f16a0435fd5b61f422aaac3ad51` |
| `src/trackC_cdkn2a_prelock.py` | pre-lock items 1-4 + C0 | `aa86d797dc2619f6223b4297e1f6ea1ee1e6f20b89a49ef164c28f606a184204` |
| `src/trackC_cdkn2a_prelock_events.py` | pre-lock item 5 (limited outcome access; flag-gated) | `3faf55e946e973bb922af3971526c98889556770d147ef3400c511dc7b081e2b` |

Frozen analysis-code hash (what the gate checks; LF-normalised concatenation of common, stats, cohort, precision_gate, analysis): **`314e70eb4925a0d9bc4a26adeeb59a9e1c99e1cb1d1db262024a7e1299e2f124`**. Any edit to those five files changes it and the real run refuses.

| `src/trackC_cdkn2a_export_covariates.py` | integration covariate block (D9), no outcomes | `86e1f6fa2d552aff0e93338dbab3add63ea71e7a90ceb42934a7d6aa9dbf52a6` |

Tests: `tests/test_trackC_cdkn2a_stats.py`, `tests/test_trackC_cdkn2a_labels_guards.py`, `tests/test_trackC_cdkn2a_synthetic.py`, `tests/test_trackC_cdkn2a_export.py`: 85 passed in 125.95 s in a scratch copy (2026-12-15).

## 2. What the pre-lock outputs show

**Nothing yet: no pre-lock JSON exists.** The CN/IDH/MGMT/GISTIC downloads (`trackC_cdkn2a_fetch.py`) were not run because the build session's permission system denied the network call to the GDC API. So these plan items are still open:

| Plan s5 item | Status |
|---|---|
| 1 ASCAT3 zero-copy prevalence in the 143 | not computed (needs ASCAT3 gene-level download) |
| 2 \|S_a\| for ABSOLUTE and GISTIC; overlap with RNA n = 108 | not computed |
| 3 2x2 tables, kappa, discordant n (= C0) | not computed |
| 4 MGMT, KPS, TSS coverage; TSS clusters; complete-case n | not computed (MGMT needs cBioPortal) |
| 5 total post-landmark events (limited outcome access) | not run by design (build brief forbids any outcome read) |
| Precision gate | not computed (needs items 3 and 5) |

The only existing counts are F2's: cohort n = 143, with STAR RNA n = 108 (IDs/covariates only).

## 3. Implementation decisions the plan leaves open (confirm or change before locking)

1. **Software.** R is not installed; `mice`, `coxphf`, `coxphw` are replaced by numpy code. Cox matches `lifelines` to 1e-6 on untied data; Firth score verified by numerical gradient; the PH test rejects 6.25% of 400 true-PH datasets at 0.05 (scratch check). Equality with the R packages is **not verified**.
2. **Landmark** 3 months = 91 days; the landmark set is per endpoint (alive for OS, PFI-event-free for PFI), time reset to the landmark.
3. **ASCAT3/ASCAT2/ABSOLUTE label** = gene-level `min_copy_number == 0` (plan s4 "partial deletions count only if the gene-level minimum is 0"). `copy_number == 0` is reported descriptively. ABSOLUTE source = GDC workflow `ABSOLUTE LiftOver` gene-level (its existence for TCGA-GBM is **unverified**: network blocked). Several primary-tumour files per case → smallest barcode; conflicts counted.
4. **GISTIC2** = Firehose `analyses__2016_01_28` GBM-TP `all_thresholded.by_genes`, value -2; fallbacks cBioPortal `gbm_tcga_gistic` then PanCan `gistic` (source recorded in the manifest).
5. **MGMT** = cBioPortal attributes whose id contains `MGMT` in `gbm_tcga_pub2013` / `gbm_tcga` / `gbm_tcga_pub`; METHYLATED → 1, UNMETHYLATED → 0, conflicting sources → missing. Availability **unverified**.
6. **RNA label** is not computed: plan s4 defers to "Track A's locked rule", which was not found. Only STAR availability is counted.
7. **Precision gate.** True HR 1.5 is placed on the ASCAT3 label; label a is a non-differential flip at the observed conditional rates. Projected half-width = 1.96 × SD of Δ̂ over 2000 simulations (unadjusted Firth Cox). \|S_a\| inside the landmark set is projected as \|S_a\| × (n at risk / 143). **C1 runs for label a only if the gate passes for both OS and PFI.**
8. **MICE.** Imputed: age (normal), MGMT and KPS≥80 (logistic), 10 cycles, approximate-Bayes coefficient draws, ridge 1.0 on standardised predictors (separation guard). Predictors: three caller labels (missing → 0 plus indicator), merged-TSS dummies, the analysed endpoint's event indicator and Nelson-Aalen H(t). Imputation is per endpoint inside each resample.
9. **PH rule.** Schoenfeld global test (Grambsch-Therneau, KM transform) on each full-data imputation; PH failure for an endpoint if the median p < 0.05 for the ASCAT3 model or any alternative-label model; then the Xu-O'Quigley average HR (weights Ŝ(t−)·n/Y(t), no Firth) is used for every label in that endpoint.
10. **C1 inference.** Holm family = the estimable hypotheses (≤ 4). Per hypothesis: material / detectable-but-small / equivalent / imprecise in the plan's order, using the full-data Rubin-pooled Δ̂. Also under the 0.105 margin.
11. **C2 CI** = bootstrap percentile (same resamples as C1); Rubin Wald CI reported beside it.
12. **Selection sensitivity.** (a) IDH-wt, ≥ 2005, ASCAT3, no treatment restriction, time zero at diagnosis; (b) the same population with delayed entry at 91 days. (Delayed entry inside the treated cohort would equal the main analysis, so (b) is read as the all-comers population.) Point estimates are compared with the main log HR at 0.223.
13. **Tipping point** uses the same 2000 resamples with re-imputation at each δ in −3 … +3 (step 0.5); C2 label per δ from the bootstrap CI.
14. **Caller-uncertainty range.** p_pos ~ Beta(n11/2+1, n10/2+1), p_neg ~ Beta(n00/2+1, n01/2+1); an ASCAT3-deleted/other-not patient stays deleted with probability p_pos; an ASCAT3-not/other-deleted patient stays not-deleted with probability p_neg; C2 refitted per draw on one imputed set (cycled).
15. **Bootstrap failures** are dropped and counted, never redrawn. Non-converged fits are counted.
16. Outcomes are the CDR-derived columns `overall_survival(_time)` and `PFI(_time)` in `data/tcga_gbm_clinical.csv` (days). Confirm this source equals TCGA-CDR (Liu 2018) before locking.

## 4. What the user must do to lock (in plan s13 order)

1. **Allow the downloads** (network access to api.gdc.cancer.gov, www.cbioportal.org, gdac.broadinstitute.org), then run
   `.venv\Scripts\python.exe -W ignore src\trackC_cdkn2a_fetch.py`
   Check `data/trackC_cdkn2a/manifest.json` (GDC data release, sources, SHA-256 per file).
2. **Pre-lock items 1-4 + C0** (no outcomes):
   `.venv\Scripts\python.exe -W ignore src\trackC_cdkn2a_prelock.py`
   Check that `cohort.n_main` = 143 (F2). If not, find out why before going on. C0 is reportable whatever happens next.
3. **Exposure check (lock step 1).** Run `git log --all -i -G "cdkn2a" --oneline -- "*.py"` (every commit that touched CDKN2A code) and `git grep -n -i -l "cdkn2a" -- "*.py"`, open each hit that also fits a survival model (Cox, hazard, KM), and paste the commands and output into the lock file; record your answer on whether you have viewed cBioPortal CDKN2A survival curves. Unresolved → `EXPOSURE_CHECK: confirmatory-unblinded`.
4. **Decide on item 5.** It is an outcome look (totals only, no exposure split). If you accept it:
   `.venv\Scripts\python.exe -W ignore src\trackC_cdkn2a_prelock_events.py --confirm-limited-outcome-access`
   It writes `output/trackC_prelock_events_<date>.json` and appends to `output/trackC_deviation_log.md`.
5. **Precision gate:**
   `.venv\Scripts\python.exe -W ignore src\trackC_cdkn2a_precision_gate.py --counts output\trackC_prelock_counts_<date>.json --events-json output\trackC_prelock_events_<date>.json`
   (`--planning` gives an F2-planning version labelled NOT the gate; the real run refuses a planning-mode gate JSON.)
6. **Searches (lock step 3):** run the plan s10.1 PubMed/Europe PMC strings and record hit counts.
7. **Register** on OSF or AsPredicted: the plan, this draft, sections 3-4 decisions, and the hashes above plus the two JSON hashes.
8. **Write `paper/trackC_lock_2026-12-13.md`** containing exactly these lines (no placeholders; the gate rejects TBD/PENDING/`<…>`):
   ```
   REGISTRATION_URL: https://osf.io/xxxxx
   REGISTRATION_TIMESTAMP: 2026-12-..T..:..:..Z
   ANALYSIS_CODE_SHA256: 314e70eb4925a0d9bc4a26adeeb59a9e1c99e1cb1d1db262024a7e1299e2f124
   PRELOCK_COUNTS_JSON: output/trackC_prelock_counts_<date>.json
   PRELOCK_COUNTS_SHA256: <sha256 of that file>
   PRECISION_GATE_JSON: output/trackC_prelock_precision_gate_gate_<date>.json
   PRECISION_GATE_SHA256: <sha256 of that file>
   EXPOSURE_CHECK: unexposed | confirmatory-unblinded
   GIT_TAG: trackC-prereg-loop4
   ```
   (Replace every example value; the angle-bracket lines above are the template, not valid values.)
9. **Freeze:** commit the code, caches, JSONs and lock file; `git tag trackC-prereg-loop4`; push.
10. **Run once:**
    `.venv\Scripts\python.exe -W ignore src\trackC_cdkn2a_analysis.py --real --workers 8`
    Output goes to `output/trackC_postlock_loop4/` (the script refuses if it exists). Expected run time ~25 min at 8 workers (synthetic timing). Any deviation goes in the deviation log.

## 5. Synthetic end-to-end runs (simulated data only; no TCGA values)

Code at frozen hash `314e70eb…f124`. Synthetic cohort seed 1: 143 treated + 90 untreated, 30 sites, true HR 1.5 on true status, ASCAT3 a 2% flip of it; ABSOLUTE sens/spec 0.90/0.94 (12% missing), GISTIC 0.93/0.96 (4% missing). B = 2000, m = 5. No failed resamples, no non-converged fits. These are simulated numbers about the code; they say nothing about TCGA.

- `output/trackC_synthetic_loop4_2026-12-15_seed1_B2000/` (normal gate). Gate failed for both labels: projected half-width 0.31-0.32 (ABSOLUTE) and 0.25 (GISTIC), above 0.223; about 9 and 6.5 expected discordant events, below 10. So C1 = not estimable. C2 OS HR 1.53 (bootstrap CI 0.94-2.52) Inconclusive; PFI went to the average-HR estimator (Schoenfeld median p < 0.05), HR 1.94 (1.19-3.12), Harmful-consistent. Selection sensitivity flagged for PFI (|Δ log HR| > 0.223).
- `output/trackC_synthetic_loop4_2026-12-15_seed1_B2000_forcedC1/` (gate overridden, a synthetic-only switch that real mode rejects) exercises C1: all four hypotheses come out "imprecise" (Δ̂ −0.42 to +0.02, Holm p 0.57-0.96).
- Run time: ~24 min alone at 8 workers. These two runs took ~1.9 h each because they ran at the same time with 4 workers each.
- Weakest point: one synthetic seed. Frequentist coverage of the bootstrap/Holm machinery was not simulated.

## 6. Integration export (D9): `output/trackC_covariates_for_integration_<date>.json`

Script: `src/trackC_cdkn2a_export_covariates.py` (not part of the frozen analysis hash; reads no outcome). Run after step 1 (fetch):
`.venv\Scripts\python.exe -W ignore src\trackC_cdkn2a_export_covariates.py`. Not yet run: it refuses without the IDH and ASCAT3 caches, which do not exist (network blocked). Tested on toy caches (`tests/test_trackC_cdkn2a_export.py`).

Top level: `plan`, `purpose`, `outcomes_read` (always false), `created_utc`, `cohort` (strict definition), `n`, `f2_reported_n` (143), `schema`, `missing_counts` (patients missing each field), `inputs` (path + SHA-256 of every cache, the clinical CSV with the columns read, and the purity file), `patients` (list, sorted by pid).

Per patient:

| Field | Type | Meaning |
|---|---|---|
| `pid` | str | TCGA patient barcode |
| `tss` | str | tissue source site code |
| `idh_call` | str | `wildtype` (cBioPortal PanCan sequenced, no non-silent IDH1/2); all strict-cohort patients are wildtype by definition |
| `cdkn2a.ascat3`, `.ascat2`, `.absolute` | 1 / 0 / null | GDC gene-level `min_copy_number == 0` per caller |
| `cdkn2a.gistic` | 1 / 0 / null | GISTIC2 thresholded == -2 |
| `age_years` | number / null | `age_at_diagnosis` |
| `mgmt_methylated` | 1 / 0 / null | cBioPortal MGMT attributes; conflicting sources → null |
| `kps` | number / null | KPS as recorded |
| `kps_ge_80` | 1 / 0 / null | KPS ≥ 80 |
| `purity_absolute` | number / null | PanCanAtlas ABSOLUTE purity, primary-tumour (-01) array, from `data/external/trackA_tcga_purity/absolute.txt` (columns `array`, `purity` only) |
| `purity_ascat` | null | ASCAT purity not fetched by this build; flag always true |
| `rna_star_available` | bool | GDC STAR-Counts primary-tumour file exists |
| `missing` | object of bool | `cdkn2a_<caller>`, `age`, `mgmt`, `kps`, `purity_absolute`, `purity_ascat` |

Weakest point: purity is ABSOLUTE only; ASCAT purity (named in the D9 request) needs an extra source that this build did not add.

## 7. Weakest points of this build

- Pre-lock counts do not exist; every count-dependent decision (gate, KPS drop, bootstrap unit) is still unknown.
- R reference packages unavailable; numpy replacements are tested against known answers, not against R.
- ABSOLUTE LiftOver availability, GISTIC Firehose reachability, and the MGMT attribute names were not checked live.
- In realistic synthetic data the precision gate fails (too few discordant events), so C1 is likely "not estimable" on TCGA, as plan s12 already expects.
