# Integration plan, Tracks A, B, C: v7 (2026-12-13)

Replaces v6. Status: DRAFT for scored review. No model fit and no outcome statistic.

**Why the goal changed again.** Fresh skeptic round 4 scored v6 clinical relevance 5/10. The reason: an RNA-first screen is rarely realistic, because centres already test DNA (NGS panels, methylation arrays). v7 moves Track A to the one setting where only RNA exists and the biomarker still matters: **CDKN2A-matched external control arms built from historical RNA-only cohorts.**

**Evidence files:**
- feasibility: `output/integration_feasibility_2026-12-12.json` and `output/integration_feasibility_v2_2026-12-12.json` (IDs and covariates only)
- prior art, rounds 1-3: `paper/integration_priorart_log_2026-12-12.md`
- primary-source checks, 14 items + round 4 facts: `paper/integration_citation_check_2026-12-13.md`

Notation:
- **✔** = VERIFIED in the citation-check file.
- **(p)** = partly verified; the scope is stated next to it.
- Everything else is a sensitivity range only.

**Exposure record (frozen).** The Burdenko label inventory (2026-12-12) counted patient-level totals only:
- 756 labels;
- 96 patients with progression;
- 40 with later non-progression;
- 33 with pseudoprogression (PsP);
- 78 deaths.

The crude contradiction proportion (~0.42) is known, so **B1 and B2 are partly exposed.** No time-resolved or covariate statistic was computed.

The plan, the B analysis code and SHA-256 hashes of every input file are committed and tagged `integration-prereg-v7`. This happens before any B code runs and before C-R opens outcomes.

**The 7 gates:**
1. Real problem with named users.
2. Logged full prior-art search.
3. One-meaning estimand.
4. n and precision before analysis.
5. Baselines first.
6. Fixed validation.
7. Pushed lock before scoring.

---

## 0. Integration goal

> **When a CDKN2A/B-deleted glioblastoma trial compares its treated patients with an external control arm drawn from historical cohorts, how much bias in the PFS hazard ratio comes from:**
> **(a)** misclassifying controls' CDKN2A status when only RNA exists;
> **(b)** the prognostic effect of CDKN2A deletion;
> **(c)** differences in how progression was called between historical and trial patients?
> **Which control-selection method and progression-confirmation rule keep total bias within a pre-set tolerance?**

**Named users and real precedent:**
- **INSIGhT reanalysis (Rahman, JCO 2026)** ✔. It compared abemaciclib with **1,144 external controls** from five trials and real-world cohorts, matched on age, sex, KPS and resection. It gave HR 1.00 (0.75-1.34). The controls were not matched on CDKN2A, and the paper says nothing about their CDKN2A status.
- **External-control methods for GBM:** Ventz 2019 ✔.
- **Biomarker-selected GBM trials that could use such controls:**

| Trial | Selection | Test | Phase / status |
|---|---|---|---|
| NCT02981940 | CDKN2A loss / CDK pathway | DNA sequencing + copy number | Ph2, 45 pts ✔ |
| NCT04074785 | CDKN2A/B loss **or** CDK4/6 gain | exome + **RNA** sequencing | terminated, n = 10 ✔ |
| TNG908, NCT05275478 | MTAP loss | NGS or IHC | terminated, n = 110 ✔ |
| TNG456, NCT06810544 | MTAP loss | not stated | recruiting, 191 ✔ |

MTAP is co-deleted with CDKN2A in most 9p21 deletions (unverified, used as context only).

**Historical RNA-only cohorts:**
- CGGA: 388 GBM, with no copy-number data on the download page ✔ (p).
- GEO GBM cohorts: GSE16011, GSE7696, GSE13041 and others, about 450 combined. Unverified.

These lack a DNA CDKN2A call, so their CDKN2A status can only be estimated, by RNA (Track A) or not at all.

**Why each track is necessary.** Each track controls one bias term:

| Track | Bias term it sets | Mechanism |
|---|---|---|
| **A** | Control-arm contamination | A's sensitivity and specificity on RNA decide what fraction of "CDKN2A-deleted" historical controls are really non-deleted. Those patients progress at a different rate. |
| **C-R** | Size of the contamination bias | The prognostic PFS HR of deletion decides how far contaminated controls shift the control hazard. Bias ≈ log-HR × contamination, in the simple model. |
| **B** | Endpoint misclassification | Historical cohorts and trials call progression differently. B measures how often first progression calls are later contradicted, by time since RT. |
| **C-S** | Total bias + design choice | A simulation combines the terms and compares control-selection methods and confirmation rules. |

**This is a simulation-based design study with transported inputs.** No patient belongs to all tracks. The only patient-level link is the TCGA check between A and C-R.

---

## 1. Track A (fixed by the user; Codex runs it)

**Question:** can bulk RNA prioritize primary GBM specimens for DNA confirmation of whole-gene CDKN2A zero-copy loss?

**Handoff:** locked sensitivity, specificity and calibrated probabilities at the operating point, with CIs. The CIs enter C-S as Beta distributions.

**Comparators inside C-S** (control-selection methods):
- (i) no CDKN2A matching, as in the INSIGhT external controls;
- (ii) **RNA-estimated CDKN2A (Track A)**;
- (iii) a naive CDKN2A-expression threshold, as a baseline;
- (iv) perfect DNA status, as a reference only. It does not exist for these cohorts.

For trial-side screening, MTAP IHC has pooled sensitivity 92.3% and specificity 97.5% (Dono 2025 meta-analysis, glioma + meningioma) ✔ (p). This number is context. A is NOT claimed to beat IHC for prospective screening.

**A-C check (exploratory, patient-level):**
- Population: strict TCGA cohort with primary-tumor RNA, n = 108.
- Comparison: A's frozen probability vs the ASCAT3 label. Report agreement (AUC, calibration) and prognostic Harrell's C.
- This is the only measured transport of A's accuracy outside CPTAC, and it feeds C-S as a sensitivity input.
- A is never refit on TCGA.
- CPTAC PDC000446 is never touched by B or C.
- TCGA/CPTAC overlap: 0/205.

---

## 2. Track B (progression): contradiction of first progression calls

**Data:** the Burdenko CSV, CC BY 4.0, labels and dates only.

**Populations:**
- **Primary:** the 175 patients with an RT end date and ≥1 follow-up ✔ (feasibility). 3 patients without any follow-up cannot contribute.
- **Sensitivity:** IDH-negative with follow-up, n = 100.

**B1 (estimand).** The Aalen-Johansen cumulative incidence of a contradicting later clinic label within 12 weeks of each patient's first progression call, under the observed Burdenko visit process.
- Death is a competing event.
- Patients are censored at the last scan.
- The reference standard is the clinic's own later label, which is not truth and may itself be wrong. This is stated.

**Strata.** <12, 12-26 and >26 weeks after RT end. A stratum with fewer than 20 calls merges into the next later stratum.
- Before lock, count first-call **times** only (dates of the first progression-labelled follow-up; no later labels). Fix the stratum structure from those counts.
- If every stratum merges, B1 is one pooled estimate. That is stated in advance.

**Visit weighting.**
- Inverse-intensity weights from an Andersen-Gill model (time since RT, previous label).
- Truncate weights at the 1st and 99th percentiles.
- If ESS < 50%, the unweighted estimate becomes primary.

**B2.** PsP bounds:
- lower = explicit PsP labels + reversals with no later progression;
- upper = all reversals.

**Decision role (fixed now).** C-S uses two endpoint-error priors:
- **L:** literature-only;
- **LB:** literature combined with B1.

**Rule:** if B1's 95% CI lies entirely outside the 95% predictive range for contradiction implied by **L**, then **LB** becomes the primary prior for the endpoint-bias term. Otherwise **L** stays primary and LB is a sensitivity analysis. In both cases, B also sets the **differential-assessment scenario**: historical controls are assessed without confirmation, trial patients with RANO 2.0 confirmation, and their difference is the B1-scaled contradiction.

**Secondary:** a call-history model with ≤3 predictors, compared with:
- face value;
- the RANO 2.0 rule;
- mRANO;
- an MGMT rule.

Validation is internal and repeated.

**Prior art:** not found in 13 logged queries. Closest:
- Hoosemans 2025 ✔ (mixed response 9.1%, classification only);
- Radbruch 2015 ✔;
- STRIDE (image classifier; full text still unread, so this stays open).

---

## 3. Track C (treatment)

### C-R: prognostic PFS HR of CDKN2A zero-copy loss

**Cohort:**
- Strict TCGA: n = 143 (IDH-wildtype by IDH1/2 mutation calls, diagnosed ≥2005, RT = TRUE, TMZ = TRUE, ASCAT3 available).
- Sensitivity: n = 187.

**Label:** ASCAT3 total copy number = 0. Sensitivity labels: ABSOLUTE, ASCAT2.

**Endpoint and origin, both stated as mismatches:**
- TCGA's "PFI" is not RANO PFS.
- TCGA has no RT dates, so the 3-month landmark from diagnosis approximates RT end.
- Covariates: age, plus KPS and MGMT where present (MGMT by multiple imputation, with the outcome in the imputation model).

**Precision (planning):** about 107 events, so the minimum detectable HR is 1.72. TCGA alone is expected to be inconclusive.

**Pooled PFS HR:**
- Kim 2026 ASAN: PFS HR 1.40 (1.05-1.85) ✔ (p). The ASAN cohort is verified. Kim's external validation cohorts were not significant and give no per-cohort HR.
- Ma 2020: PFS HR 1.57 (1.04-2.36) ✔. This comes from the NGS-tested subset, 150 of 367.
- TCGA: new.

**Method:** Bayesian random effects, τ ~ half-normal(0, 0.5), with sensitivity at 0.25 and 1.

**Kim-selection sensitivity:** because Kim's external cohorts were null, rerun with a prior centred on HR 1.1 (range 1.0-1.2).

**Excluded:** Hsu 2022 (OS only) ✔ and Noack 2024 (OS only; reconstructed IPD that includes Hsu) ✔.

**Role:** a harmonised input. No novelty is claimed.

### C-S: simulation of external-control bias (HPC)

**Generative model (explicit):**

1. **Trial arm.**
   - Patients have CDKN2A deletion, confirmed by DNA.
   - Control-equivalent progression hazard: baseline λ0(t) × HR_CDKN2A (pooled posterior).
   - Treatment HR scenarios: 1.0 (null), 0.8, 0.7.
   - An optional drug effect on PsP, with HR_PsP between 0.5 and 1.5. This is a stated scenario, because bias arises mostly when PsP differs between arms.

2. **Historical control arm.**
   - A historical cohort of n_H patients, true CDKN2A prevalence π (sensitivity 40-56%, unverified).
   - Controls are selected by method (i)-(iii) above. Contamination = P(non-deleted | selected), from A's sensitivity, specificity and π.
   - Non-deleted controls progress with λ0(t).
   - Deleted controls progress with λ0(t) × HR_CDKN2A.
   - Assessment: no confirmation rule (historical practice). A PsP event is called progression.

3. **Baseline hazard.** Calibrated to Stupp 2005: median PFS 6.9 months ✔.
   - Stupp used modified WHO criteria, including steroid need and no PsP exclusion. So this baseline **includes** misread PsP, which matches how historical controls were assessed. This is stated.

4. **PsP onset.** A latent hazard from the end of RT.
   - Each source is fitted with its own conditional likelihood:
     - Radbruch 2015: newly flagged patients at months 1, 4, 7 and 10, 6/45, 2/17, 1/9, 0/8 ✔. These are not cumulative; each count is conditional on a ≥25% increase at that month.
     - Hoosemans 2025: 51/175, among patients with new enhancement ✔.
     - Balaña 2017: PsP 56/256 and early progression 70/256, whole cohort ✔.
     - Brandes 2008: MGMT effect, among 50 patients with enlargement ✔.
   - A between-study random effect on the log-odds of PsP.
   - Report the posterior predictive fit for each source.

5. **Trial assessment.**
   - Scans every 8 weeks.
   - Confirmation rules: (α) face value; (β) RANO 2.0 within 12 weeks after RT ✔ (a consensus rule); (γ) confirmation at any time.
   - Endpoint-error prior: L or LB, chosen by the B rule above.

6. **Analysis per simulated trial.** Cox model, trial arm vs external controls, giving the observed PFS HR.

**Estimands:**
- bias in log(HR) relative to the true treatment log(HR);
- type I error at a true HR of 1.0;
- power at a true HR of 0.7;
- coverage of the 95% CI.

**Design rule:** the best (control-selection method × confirmation rule) design keeps |bias in log HR| ≤ 0.05 and type I error ≤ 0.10, and then maximizes power. Tolerances 0.025 and 0.10 are sensitivity analyses.

**Net benefit for EVPPI:** NB = −(|bias| + 0.5 × (type I error − 0.05)₊). The weights are pre-fixed and stated.
- EVPPI uses the Strong regression method.
- It ranks which input (A's sensitivity/specificity, π, HR_CDKN2A, PsP parameters, B1, HR_PsP) most changes the best design.
- **A's value:** the NB difference between method (ii) and method (i).

**Calibration gate (only quantities NOT used in fitting):**
- Hoosemans mixed response 9.1% ✔.
- B1 and B2. B1 is fitted only under LB, so it is a check only under L.
- Stupp OS 14.6 months ✔, as a loose check on the control course.

Matching these does not validate unmeasured inputs. This is stated.

**Compute:** about 10⁴ trials per cell × a design grid × a PSA, run on Tufts HPC. The old simulator is retired.

**Pre-declared reportable nulls:**
- A adds no value over method (i), because contamination bias is small when HR_CDKN2A is near 1.1-1.4.
- Endpoint bias is negligible when PsP does not differ between arms.

Both are findings, not failures.

**Prior art:** logged rounds 1-3, plus round 4 facts. Found:
- external controls in GBM: Ventz 2019 ✔; the INSIGhT 2026 reanalysis ✔ (no CDKN2A matching);
- enrichment and screening simulation: Polley/Korn/Freidlin 2019; BioPET;
- confirmation and surrogacy: Youssef 2023 / RANO 2.0 ✔.

Not found: selection of external controls using an RNA-inferred biomarker (2 searches only, so this is an absence, not proof). Also not found: any simulation combining biomarker misclassification of controls, prognostic effect and progression-call misclassification in GBM.

**Search limits, stated next to the claim:** no Embase or Scopus search; some PubMed hits were not screened. Run before lock: a dedicated search on "progression misclassification bias PFS hazard ratio simulation", "external control biomarker misclassification" and "RNA inferred copy number external control".

---

## 4. What "solved" means

| Part | Deliverable | Still a result if... |
|---|---|---|
| **C-S (headline)** | Bias, type I error and power of CDKN2A-selected trials with external controls, per control-selection × confirmation rule; an EVPPI ranking; the value of A | Nulls are pre-declared as findings |
| A | Measured value of RNA-estimated CDKN2A for building external controls from RNA-only cohorts, plus a TCGA transport check | Value is ≈0: then CDKN2A matching does not matter for external controls, which is useful to trialists |
| B | First fixed-window contradiction CIF of first progression calls on an open cohort; sets the endpoint-error prior by a fixed rule | Wide CI: reported, and L stays primary |
| C-R | Harmonised TCGA PFS estimate + pooled PFS HR | TCGA inconclusive (expected) |
| Integration | One design answer that needs A (contamination), C-R (its size), B (endpoint error) and C-S (combination) | — |

## 5. Primary choices (fixed)

- **Endpoint-error prior:** L, unless the B rule triggers LB.
- **Contradiction window:** 12 weeks.
- **Burdenko cohort:** n = 175.
- **TCGA cohort:** strict (n = 143), with a 3-month landmark and ASCAT3.
- **Pooled PFS HR:** Kim + Ma + TCGA.
- **Trial assessment:** 8-week scans.
- **Thresholds:** |bias| ≤ 0.05; type I error ≤ 0.10.
- **Default scenarios:** HR_PsP = 1, π = TCGA zero-copy fraction (label count at lock).
- **Visit weighting:** unweighted if ESS < 50%.

## 6. Before tag

1. Count first-call times (dates only) and fix the strata.
2. Count the TCGA ASCAT3 zero-copy prevalence (labels only).
3. Run the 3 searches.
4. Read the STRIDE full text.
5. Hash all inputs.
6. Commit, then tag `integration-prereg-v7`, then push.
