# Integration plan, loop 1 (2026-12-13): how much can label error and false early progression bias CDKN2A hazard ratios in IDH-wildtype glioblastoma?

**Status:** draft for scored review. Not locked. No real input has been loaded into the bias model. Replaces `integration_plan_v11_jointQBA_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[H]** Track A handoff: `C:\Users\vihan\.codex\worktrees\a23\science\output\trackA_handoff_2026-12-13.json` and `...\paper\trackA_HANDOFF_2026-12-13.md`. Track A's question and numbers are fixed by its owner; only its locked counts are used here.
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`
- **[C]** `paper/integration_citation_check_2026-12-13.md`
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl`
- **[S1]** searches in this fix round (section 10)
- Track plans: `paper/trackB_plan_loop1_2026-12-13.md`, `paper/trackC_plan_loop1_2026-12-13.md`

## 0. What changed from v11
- Claim narrowed to **application level**. Joint exposure-plus-outcome bias analysis is an existing method family; this plan says so.
- The FDA external-control guidance is dropped as support; it belonged to the old topic.
- Endpoints are separated: OS, imaging PFS and TCGA PFI each get their own event-error model. B's rate is applied only to imaging PFS.
- Track A gets a concrete, testable role: in TCGA, the same patients have an RNA label (A's scorer) and a DNA label (ASCAT3), so the bias model's predicted attenuation can be **checked against an observed one**.
- Correction methods are named (MC-SIMEX; SIMEX for time-to-event outcomes; probabilistic bias analysis), with an order of operations and ADEMP validation.
- Numeric decision rules for R2 and R4; a tiered deliverable rule; a frozen literature table.

## 1. Question

> In IDH-wildtype glioblastoma, published adjusted hazard ratios for CDKN2A deletion run from 1.38 to 2.19 for OS and 1.40 to 2.02 for PFS, mostly from single institutions, while multi-cohort checks including TCGA are weak or null ([C] items 6-9; [R]). (1) How far can two measurement errors move such a hazard ratio: error in the CDKN2A label (assay or proxy), and false early progression calls? (2) Using measured error rates, how much error would be needed to bring each published estimate into agreement with the TCGA estimate from Track C, and is that amount plausible?

One spread is used throughout: **OS 1.38-2.19; PFS 1.40-2.02** (section 4 table).

## 2. Users and decision

- **Trial designers choosing the CDKN2A/MTAP test for eligibility or stratification.** Verified: NCT05275478 (TNG908) accepted MTAP deletion by NGS **or** MTAP loss by IHC; NCT05094336 (AMG 193) accepts homozygous CDKN2A/MTAP loss in tissue or blood or lost MTAP expression; NCT02981940 uses DNA copy-number reports [C, Round 4 items 2 and 4]. So trials already mix DNA and IHC-proxy labels. The decision this informs: **what minimum label sensitivity and specificity keep the prognostic HR bias below a stated size** (output: a tolerance curve; section 5.4). That is a concrete threshold a protocol could cite.
- **Meta-analysts** pooling CDKN2A HRs across assays and endpoints.
- **Not claimed:** any change to grading or treatment. CDKN2A deletion does not change the WHO grade in IDH-wildtype GBM. IDH-mutant astrocytoma, where it does, is out of scope because no project track measures inputs there.

**Measurement-error guidance cited instead of FDA:** RANO 2.0's confirmation rule for progression within 12 weeks of RT [C item 13]; the p16 and MTAP IHC accuracy meta-analyses [C Round 4 item 2]. Lash, Fox and MacLehose (*Applying Quantitative Bias Analysis to Epidemiologic Data*, 2nd ed., 2021) is the methods reference; **not re-read this round**.

## 3. Estimands

- **Target:** for each source, the conditional log HR of CDKN2A homozygous deletion for that source's own endpoint and adjustment set. Cox HRs are non-collapsible, so corrected HRs are compared only within an endpoint, and adjustment-set differences are listed, not removed.
- **Three endpoints, never pooled:**
  - **OS**: no event-call error. Exposure correction only.
  - **Imaging PFS** (Kim PFS, Ma PFS): event error from false early progression, prior from Track B.
  - **TCGA PFI** (Track C): a recorded new-tumour-event interval, not adjudicated from imaging. Track B's rate is **not** transferred. A separate prior, Uniform(0, 0.30) for the false-event share, is used and labelled **assumed**. Its upper end is set at the RANO 2.0 wording "up to 30%-40%" for early PsP [C item 13], minus a margin because PFI events also include death.

## 4. Inputs (each frozen at lock)

### 4.1 Track A: RNA label error [H]
- Locked counts on interpretable same-specimen DNA: TP 29, FN 1, TN 24, FP 8 (sensitivity 29/30, specificity 24/32).
- **Mixed calls (13/75: 8 prioritised, 5 deferred) [H]:**
  - Best case (primary as reported): mixed excluded → 29/30, 24/32.
  - Worst case: prioritised mixed counted as false positives, deferred mixed as false negatives → sensitivity 29/35, specificity 24/40.
  - Both are always reported.
- **Prior:** Beta(1 + successes, 1 + failures), stated separately from the exact CIs as [H] requires.
- **Transport:** [H]'s reference is GDC AscatNGS on WGS; Track C uses ASCAT3 on SNP6. [H] says a comparison on ASCAT3 "would change both cohort and reference workflow". Therefore the RNA-vs-ASCAT3 concordance is **measured** in TCGA (5.5) before A's rates are applied to TCGA, and the prior is widened to cover any gap.
- **Where A applies:** no published CDKN2A HR used an RNA label (searches in [R]). So A is used (i) as a scenario input for future RNA-labelled analyses and (ii) in the TCGA validation test (5.5). It does **not** explain the published spread.

### 4.2 Track B: false early progression [Track B plan]
- Input: B2 (share of first suspicious visits labelled pseudo progression) or B1 (call-anchored reversal CIF at 84 days), whichever Track B reports as primary after its provenance check.
- Applied only to imaging PFS. Treated as an **apparent** rate: B1 is an upper bound on PsP reversal. Prior: Beta from B's counts, with the effective sample size halved to widen it for single-centre transport.
- **Population fit (not equal):** Burdenko is IDH-negative after RT; TMZ use is **not recorded** in the CSV [R]. Kim and Ma are IDH-wildtype, RT-treated (Ma) [C].
- **MGMT dependence:** Brandes 2008, 21/23 methylated vs 11/27 unmethylated among enlarging lesions [C item 3]; Kong 2011, 15/40 vs 8/33 [R]. Used to split p_FP by MGMT.
- **CDKN2A-MGMT association:** taken from TCGA covariates; because TCGA also gives the Track C estimate, the two are bootstrapped together so their correlation is carried.
- **Differential error by CDKN2A:** no data [R]. Range ±50% on p_FP, always reported as a full range, never a chosen point.

### 4.3 Literature labels
- p16 IHC (IDH-wt GBM subgroup): sensitivity 80.8%, specificity 68.3% [C Round 4 item 2]. Counts not extracted; prior uses the 10-study, 1,087-sample size as an upper bound on effective n, halved.
- MTAP IHC: pooled 92.3% / 97.5% across meningioma and glioma, no IDH-wt GBM figure [C]. Marked as a weak prior.
- DNA labels (NGS, SNP array, methylation array): **not perfect**. Methylation-array vs DNA-seq CDKN2A log2 correlation R = 0.82 (n = 29) [C Round 4 item 3]; no 2 × 2 accuracy found. DNA labels get sensitivity and specificity priors Uniform(0.90, 1.00), labelled **assumed**.
- PsP onset timing: Radbruch 2015 per-timepoint counts 6/45, 2/17, 1/9, 0/8 [C item 2].

### 4.4 Frozen literature table (inclusion: IDH-wt GBM, CDKN2A homozygous deletion, adjusted HR with CI reported)

| Study | Endpoint | HR (95% CI) | n | Label | Progression criteria | Usable for correction? |
|---|---|---|---|---|---|---|
| Kim 2026 | OS | 1.38 (1.05-1.80) | Asan + 840 external | NGS | n/a | exposure only |
| Kim 2026 | PFS | 1.40 (1.05-1.85) | Asan | NGS | not extracted | joint |
| Ma 2020 | OS | 1.57 (1.003-2.46) | 367 (150 tested) | F1CDx NGS | n/a | exposure only |
| Ma 2020 | PFS | 1.57 (1.04-2.36) | 367 | F1CDx NGS | not extracted | joint |
| Hsu 2022 | OS | 2.192 (1.343-3.578) | 167 | not extracted | n/a | exposure only |
| Noack 2024 | OS | 1.5 or 1.6 (1.1-2.1) | 212 IDH-wt | mixed | n/a | **excluded**: likely overlaps Hsu [C] |

Ma's RT+TMZ subset (PFS 2.02) is a sensitivity row. The table is completed (n per arm, prevalence, median, KM availability) from the primary papers and written to `output/integration_literature_extraction_2026-12-13.json` by script before lock. Studies lacking n, prevalence and events are moved to "tipping point only". The search for further studies is Track C's screen (Track C plan section 9); its result freezes this table.

**Consequence stated plainly:** all included published HRs used DNA labels. So for the published spread, the exposure-error component can only be DNA-assay error (assumed prior), and the event-error component applies to two PFS estimates. Any statement about "explaining the spread" rests on these few rows.

## 5. Method

### 5.1 Data-generating model (simulation)
True exposure X (homozygous deletion); observed label X* by label-type sensitivity and specificity; true progression time T; observed time T*: with probability p_FP (by MGMT, ± differential by X), a false event occurs at a time drawn from a distribution fitted to the Radbruch onset counts. Censoring and death as in each source.

### 5.2 Correction algorithm (individual-level: TCGA, and pseudo-IPD)
1. **Event error, outer loop:** multiple imputation of the event shift (m = 20): for each observed early event, draw whether it is false from the p_FP prior; if false, move the event to a later time drawn from the cohort's post-landmark event distribution or censor at last follow-up. For time-to-event outcome error, the SIMEX extension of Oh et al. 2017 (PMC5810403, [S1-c]) is run as a second method.
2. **Exposure error, inner loop:** MC-SIMEX (Küchenhoff, Mwalili and Lesaffre 2006, Biometrics; **not re-read**) with quadratic and log-linear extrapolants, λ ∈ {0.5, 1, 1.5, 2}, B = 100 per λ. A Bayesian probabilistic bias analysis (Beta priors on sensitivity and specificity, record-level reclassification) is the cross-check.
3. Combine with Rubin's rules over the outer loop; variance by bootstrap of the whole procedure (B = 500).

**Published studies (aggregate data):** pseudo-IPD by the Guyot method where KM curves with numbers at risk exist; otherwise tipping-point analysis only, from reported n, prevalence, events and HR.

### 5.3 Validation before any real input (ADEMP, Morris et al. 2019)
- Aims: bias and coverage of the combined procedure, not each part alone, including differential error by MGMT.
- Benchmarks: no error → bias of log HR within ±2 MCSE of 0; exposure error alone → compare with a large-n (n = 10⁶) simulated reference, not an approximate formula.
- Gates: coverage 95% ± 2%; MCSE ≤ 0.01 on log HR. Number of repetitions set from a pilot.
- **If a gate fails:** switch that correction to the Bayesian bias analysis and re-run the gate once. If it still fails, report forward results (R1) and tipping points only, and state the failure.

### 5.4 Forward analysis and tolerance curves (R1)
True HR ∈ {1.0, 1.2, 1.4, 1.6, 2.0} × label sensitivity/specificity grid × p_FP grid × differential settings. Report the observed HR distribution, whether the two errors add or interact, and PH violation. **Tolerance curve:** for each true HR, the set of (sensitivity, specificity) that keeps bias in log HR below 0.05 and 0.10. This is the trial-design output. It is a standard tipping-point analysis, presented as a convenience output, not as a methodological contribution.

### 5.5 TCGA validation of the bias model (A → C)
- In TCGA, 108 of the 143 have primary STAR RNA [F2]. Run A's frozen scorer on them (allowed by [H]; inputs must be GDC STAR Counts with GENCODE v36 headers, the same pipeline [H] requires).
- Before any outcome: the 2 × 2 table of A's RNA label vs ASCAT3 zero-copy. If sensitivity or specificity differs from [H] beyond its 95% CI, the TCGA-measured rates are used for the TCGA test and the transport gap is reported.
- Test: predicted HR under the RNA label (bias model applied to the ASCAT3 HR, using the TCGA-measured error rates) versus the observed RNA-label HR on the same patients. Agreement if the observed log HR lies in the model's 95% prediction band. With about 80 events in this subset ([F2] `strict_ASCAT3_RNA` 80.8, planning), this test is weak; it is reported as a check, not a proof.

### 5.6 Inverse analysis (R2, R3)
For each published row and endpoint: the smallest error (on a 1-D path from measured priors toward worse error) that moves its corrected HR so that its CI includes the Track C point estimate for the matching endpoint (OS to OS; PFS to PFI only as a labelled cross-endpoint sensitivity).

### 5.7 Variance decomposition (R4)
First-order and total Sobol indices of the corrected log HR over the data-grounded priors (sections 4.1-4.3), not over analyst-chosen grids.

## 6. Pre-declared results and rules

- **R1** (always reportable): bias size for each error, alone and combined.
- **R2** (per study, per endpoint):
  - "**Explained by plausible error**" if the needed error lies inside the 95% prior region for that study's label type and endpoint.
  - "**Not explained**" if it lies outside.
  - "**Indeterminate**" if the Track C CI contains both 1.0 and that study's HR.
  - Also reported descriptively: random-effects τ² before and after correction, per endpoint (3-4 studies; flagged as unstable).
- **R3:** corrected TCGA HR and corrected published HRs with 95% intervals.
- **R4:** an error "dominates" if its total Sobol index is ≥ 0.5.
- **R5:** TCGA validation (5.5): agree / disagree / underpowered (band wider than 1.0 on log HR).
- Negative and indeterminate results, and every grid cell, are published. A deviations log is kept.

**Tiers (what is reported if inputs fail):**
- Tier 1, guaranteed: R1 and tolerance curves (simulation only).
- Tier 2: adds R3 and R5 when Track C is complete.
- Tier 3: adds R2 when Track B is complete and the literature table is frozen. If B is withdrawn or fails, imaging-PFS event error uses an assumed prior from the RANO 2.0 range [C item 13], labelled assumed.

## 7. Precision checks (planning)
- Track A specificity 24/32: exact 95% CI 56.6-88.5% [H]. Worst-case mixed rule 24/40.
- Track B: at 50 first calls and a rate near 0.4, half-width about ±0.14 (Track B plan section 7).
- Track C: SE(log HR) ≈ 0.19 at 107 planned events (Track C plan section 7).
- Expected consequence: R2 will often be "indeterminate". That is a pre-declared, reportable outcome. If the Track C CI half-width on log HR exceeds 0.45, R2 is reported only as tipping values, without labels.

## 8. Population table

| Source | IDH | Treatment | Era | Timing | Main mismatch |
|---|---|---|---|---|---|
| A: CPTAC (PDC000204/446) [H] | GBM, one primary per patient | not used | CPTAC | specimen | label study only |
| B: Burdenko [R] | IDH-negative (101 of 114 tested) | RT; TMZ not recorded | 2014-2020 (page) | from RT end | TMZ unknown; one centre |
| C: TCGA [F2] | IDH-wt by mutation calls | RT + TMZ | ≥ 2005 | 3-month landmark from diagnosis | PFI not imaging-based |
| Kim, Ma, Hsu [C] | IDH-wt | RT (Ma); others not extracted | recent | from diagnosis or RT | different assays and adjustment |

Each mismatch gets the widened priors stated in section 4.

## 9. Bias control
- Track A: finished as a triage tool, incremental superiority failed [H]; only locked counts are used. No recalibration.
- Track B: crude counts were seen before its plan (Track B plan section 5); the integration has seen no B1 or B2 value.
- Track C: unopened; possible older TCGA exposure is being checked (Track C plan section 4 item 7).
- Lock: code written and validated on simulated data first; plan tagged `integration-prereg-loop1`; SHA-256 of all inputs; inputs loaded in order A → C → B as each finishes.
- Compute: estimated from a pilot on local CPU; no core-hour figure is claimed until the pilot runs.

## 10. Novelty: claim and search log

**Claim (application level):** a bias analysis of CDKN2A prognostic HRs in IDH-wildtype GBM that combines measured proxy-label error with MGMT-dependent false early progression, kept separate by endpoint, plus a same-patient check of the bias model in TCGA. Joint multiple-bias analysis of exposure and outcome misclassification is an **existing method** (Lash, Fox and MacLehose 2021; Fox 2005; Greenland 2005; all **not re-read** this round). SIMEX for time-to-event outcome error exists (Oh 2017 [S1-c]).

**Possibly new technical element (unverified):** a false-progression model with an onset-time distribution fitted to PsP timing and split by MGMT. No search has yet shown whether a published PFS-bias model does this. Until it does, no methodological novelty is claimed.

**What the same-patient TCGA check adds:** a direct empirical test of predicted attenuation, which a tipping-point or E-value analysis does not give. Whether others have done this for any copy-number marker is **not checked**.

**Search log**
- [R] Firecrawl web, 7 queries + 2 scrapes (no hit counts): found Ackerman 2024 (PMC12443075, outcome error only), Liu 2014 (PMC4107031), Guo 2025 (Pharm Stat), Ahrens 2012 (PMC3489973), Zucker & Spiegelman 2008, Yang 2021, Edwards 2025/26, doi 10.1111/stan.70028 (snippet only).
- [S1-c] Firecrawl web, 2026-12-13, "simultaneous exposure and outcome misclassification time-to-event hazard ratio bias analysis MC-SIMEX Cox progression-free survival": 8 results; on-topic: Oh et al. 2017 (PMC5810403), SIMEX extension for Cox with outcome error. No joint exposure-plus-event correction in the results.
- [S1-a] see Track B plan: RANO 2.0 text confirms the RANO/mRANO/iRANO comparison study.
- **Still to run before lock** (logged with strings, dates, counts): PubMed and Europe PMC for MC-SIMEX survival; Meier 2003 and Balasubramanian-Lagakos event misclassification; Dodd 2008 and Stone 2011 PFS assessment bias; pseudoprogression bias on PFS hazard ratios; full text of doi 10.1111/stan.70028; CDKN2A RNA/IHC proxy prognosis. If any already does the claimed combination, the claim narrows to "application to GBM CDKN2A with measured inputs".

## 11. Weakest points
1. The published set is small (3 OS, 2 PFS rows) and all DNA-labelled; DNA-label error is an assumed prior.
2. B's rate comes from one centre with undocumented labels; it is applied only to imaging PFS.
3. TCGA PFI event error is assumed, not measured.
4. Track A error rates come from 62 specimens, with a worst-case variant; transport to TCGA is measured, not assumed, but on a small subset.
5. Differential error by CDKN2A is unmeasured (±50% range).
6. R2 is likely "indeterminate" for several rows; this is pre-declared.

## 12. Order
1. Run and log the remaining searches; update section 10.
2. Build simulator and corrections; pass ADEMP gates (5.3).
3. Freeze the literature extraction JSON (script-written) and lock.
4. Run Tier 1.
5. Add Track A inputs and the TCGA concordance table (no outcomes), then Track C (Tier 2), then Track B (Tier 3).
6. Write up with all tiers that completed.
