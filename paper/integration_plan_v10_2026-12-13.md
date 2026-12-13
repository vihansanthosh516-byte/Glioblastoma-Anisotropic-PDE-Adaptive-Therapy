# Integration plan v10 (2026-12-13): a clean, standalone plan

This file replaces v1–v9 and is meant to be read on its own. Status: DRAFT for scored review. No B or C outcome data have been analysed.

**Evidence files** (every number below cites one of these):
- **[H]** Track A handoff: `C:/Users/vihan/.codex/worktrees/a23/science/output/trackA_handoff_2026-12-13.json` and `paper/trackA_HANDOFF_2026-12-13.md` (codex/a23, pushed at 631ff49).
- **[K]** Track A clinical hook: `paper/trackA_clinical_hook_2026-12-13.md` (same worktree).
- **[F]** Feasibility counts, IDs and covariates only: `output/integration_feasibility_2026-12-12.json` and `output/integration_feasibility_v2_2026-12-12.json`.
- **[C]** Primary-source citation check: `paper/integration_citation_check_2026-12-13.md`.
- **[P]** Prior-art log: `paper/integration_priorart_log_2026-12-12.md`.
- **[X]** Exposure file, to be written before the lock: `output/integration_exposure_2026-12-13.json`. It records the Burdenko label counts that have already been seen.

Track A status (Codex): its triage test passed [H]. It did not beat existing methods, and its calibration is weak [H]. Track A is **not finished as a research contribution**. This plan uses only its locked operating characteristics, which the handoff allows as a design or sensitivity input [H].

---

## 1. The integration question

> **Design question.** A whole-gene CDKN2A zero-copy glioblastoma study compares DNA-confirmed treated patients with historical controls whose CDKN2A status must be inferred. How large is the bias in the treatment effect estimate, and which choice of (control CDKN2A assignment method × progression-confirmation rule) keeps bias, type I error and power within stated tolerances?

**Type of study.** This is a **simulation-based design study**. It is not an analysis of an existing trial. The decision maker is a trial statistician who is choosing a control-selection and endpoint rule before running an external-control comparison.

**Why the question is relevant (verified precedent):**
- GBM external-control reanalyses already match controls on clinical variables and MGMT only. The INSIGhT reanalysis used 1,144 MGMT-unmethylated external controls with no CDKN2A matching (Rahman, JCO 2026;44:2048, PMID 42172567 [C]).
- Published GBM work already infers copy number from RNA when DNA is missing (Genome Medicine 2023, doi 10.1186/s13073-023-01165-8 [K]).
- External-control methodology for GBM exists (Ventz 2019 [C]).

No verified public RNA-only cohort with RT+TMZ and progression dates is claimed. CGGA and GEO are named only as examples of the *kind* of source. Their contents are unverified.

**Scope:**
- Population: newly diagnosed, IDH-wildtype GBM after RT+TMZ. The label is **whole-gene CDKN2A zero-copy**.
- Out of scope: CDKN2A/B-only loss, MTAP-only loss, and trial eligibility rules. These are stated limits.
- Out of scope: recurrent-GBM trials.

---

## 2. The decision and its utility (fixed before any run)

The actions are pairs of (assignment method a × confirmation rule r).

**Assignment methods:**
1. **none**: controls are not filtered by CDKN2A.
2. **A**: Track A decision, using its locked operating point [H].
3. **G**: the genome-wide comparator reported in [H].
4. **E**: a naive CDKN2A expression threshold, using the comparator in [H] if present. Otherwise the cutoff is set to match A's referral rate.
5. **D**: DNA for every control. This is a reference arm: an upper bound on what any marker can achieve.

**Confirmation rules** applied to historical-control endpoints:
1. face value;
2. RANO 2.0 confirmation within 12 weeks after RT [C];
3. confirmation required at any time.

**Primary operating constraints:**
- one-sided type I error ≤ 0.025 at true treatment HR = 1;
- |bias in log HR| ≤ 0.05.

**Objective:** among the actions that meet both constraints, choose the one with the highest power at true treatment HR = 0.7. Ties are broken by the fewer DNA tests used.

**Sensitivity tolerances:** bias {0.025, 0.10}; type I error ≤ 0.05.

**Value of information (EVPPI).** The utility is U = power × 1{constraints met}. This is a 0/1-feasibility power utility. EVPPI uses the Strong regression method. It ranks which uncertain input would most change the chosen action. That ranking answers: which track's input matters?

---

## 3. One numeric handoff per track

| Track | Handoff into the simulation | Source |
|---|---|---|
| **A** | Sensitivity 29/30, specificity 24/32 at the locked point. Priors: Beta(29.5, 1.5) and Beta(24.5, 8.5) (Jeffreys). Mixed calls (13/75) are carried as **unresolved**, as [H] instructs. In the simulation, unresolved specimens are not assigned, which reduces control n. | [H] |
| **B** | The false-progression probability p_FP for a historical-control progression call that is not confirmed. | Track B result (section 5) |
| **C-R** | HR_CDKN2A, the prognostic PFS effect of zero-copy loss. Enters as a grid {1.0, 1.2, 1.4, 1.6}. C-R's estimate sets the weight on each grid point. | Track C-R (section 6) |

**Role of A.** The trial arm is DNA-confirmed. So A's sensitivity affects efficiency only (how many true-deleted controls are kept). A's specificity affects bias (how many non-deleted controls get in).

**Analytic preview** (to be checked by simulation):
- Contamination c = 1 − PPV(π), where π is the prevalence.
- At π = 0.5: PPV = 0.967 / (0.967 + 0.25) = 0.795, so c = 0.205.
- Approximate bias = c × log(HR_CDKN2A):

| HR_CDKN2A | Bias, method none (c = 0.5) | Bias, method A (c = 0.205) |
|---|---|---|
| 1.5 | 0.203 | 0.083 |
| 1.2 | 0.091 | 0.037 |

- Direction: contaminated controls progress more slowly. So this term biases the estimate **against** the drug. Unconfirmed false progressions in the controls shorten control PFS. That term biases the estimate **toward** the drug.
- **Therefore the two terms can cancel.** Whether they cancel, add, or produce non-proportional hazards is the study's main finding.
- The simulation reports where the analytic approximation fails: under non-proportional hazards, and under RMST compared with HR.

---

## 4. Simulation (Track C-S), fully specified

**Arms and timing:**
- Trial: n = 60 DNA-confirmed zero-copy patients.
- Historical pool: n_H = 300, before selection.
- Accrual: 24 months. Minimum follow-up: 12 months. Administrative censoring applies. Loss to follow-up: 5% per year.

**Baseline hazard:**
- Piecewise-exponential.
- The mixture of 50% deleted and 50% non-deleted patients is calibrated to median PFS 6.9 months (Stupp 2005 [C]). Stupp used modified WHO criteria in an unselected population, which includes PsP calls and some IDH-mutant patients. This is stated.
- The non-deleted baseline is then solved from that mixture, so the effect is not counted twice.

**Control hazard:**
- The explicit mixture h(t) = [w S_d h_d + (1−w) S_n h_n] / [w S_d + (1−w) S_n], with w = PPV(π).
- The trial arm uses h_d × HR_treat.

**False progression:**
- Each control is called "progressed" falsely with probability p_FP, at a time drawn from the PsP-onset distribution.
- PsP onset timing is fitted to Radbruch 2015. Of 79 patients first flagged with a ≥25% enhancement increase out of 548, the PsP counts were 6/45, 2/17, 1/9 and 0/8 at months 1, 4, 7 and 10 [C]. The likelihood is conditional on being flagged.
- Rule (ii) removes false calls that resolve within 12 weeks after RT.
- Rule (iii) removes all false calls that resolve.

**Residual confounding:**
- Scenarios with a log-HR offset of 0 (primary) and ±0.1. Results are reported with and without the offset.

**Estimands:**
- Cox log-HR bias (primary).
- RMST difference at 18 months (co-primary, robust to non-proportional hazards).
- Type I error, power, and 95% CI coverage.

**Grid, one-at-a-time around a base case:**
- Base case: π = 0.5, HR_CDKN2A = 1.4, p_FP = B's estimate, offset 0, sizes 60/300.
- Full factorial only over **assignment (5) × rule (3) × HR_treat {1.0, 0.7}**, which is 30 cells.
- Each other factor is varied one at a time over its range. That gives about 30 × (1 + 4 + 3 + 3 + 2 + 2) ≈ 450 cells.

**Monte Carlo:**
- A pilot of 500 trials per cell estimates SD(log HR).
- Then n_sim is chosen so that MCSE(bias) ≤ 0.005 and MCSE(type I error) ≤ 0.004. For example, 1,500 trials gives about 0.0056, so the expected range is 2,000–5,000 trials per cell.
- Compute: about 450 cells × 5,000 trials × Cox fit ≈ 2.3 × 10⁶ fits, roughly 300–600 core-hours. This fits on Tufts HPC.

**Calibration gates, using quantities NOT used in fitting:**
- The simulated mixed-response fraction is within ±5 points of 9.1% (Hoosemans 2025 [C]).
- The simulated median PFS of the trial-eligible deleted arm under HR_CDKN2A = 1.4 is ≤ 6.9 months (the direction check).

**Validation:** unit tests on known closed-form cases. No contamination and no false progression gives bias ≈ 0. Contamination only matches c × log HR within MCSE when hazards are proportional.

---

## 5. Track B question (progression): measured input p_FP

> **B. In IDH-negative GBM after chemoradiation, what fraction of first "progression" calls are contradicted by a later clinic label within 12 weeks, with death as a competing event?**

**Data:**
- Burdenko-GBM-Progression clinical CSV (CC BY 4.0 [C], on disk). Labels and dates only.
- Primary population: IDH-negative patients with an RT end date and ≥1 follow-up, n = 100 [F].
- Sensitivity population: all 175 patients with follow-up [F].

**Estimand:**
- B1 = Aalen-Johansen cumulative incidence of a contradicting later label within 12 weeks of the first progression call. Death is a competing event. Patients are censored at their last scan.
- B1 is reported overall (primary) and by call time (≤12 vs >12 weeks after RT; secondary).
- The reference standard is the clinic's own later label, not histology. This is stated.

**Exposure (disclosed) [X]:**
- Before this plan, patient-level totals were seen: 96 of 180 patients had ≥1 progression label, and 40 of those had a later non-progression label.
- The secondary strata and the 12-week window were chosen after that. 12 weeks matches RANO 2.0 [C].
- File [X] is written and hashed before the lock.

**Precision:** the number of first calls in the primary population is counted from dates only before the lock. The planning estimate is about 50–55, which gives a 95% CI half-width of about ±0.13 overall.

**Handoff:** p_FP is drawn from a Beta distribution fitted to B1's counts. Two alternatives are run one at a time:
- the B2 lower bound (explicit PsP labels only);
- the literature PsP rate of 29.1% (Hoosemans 51/175 [C]).

If p_FP never changes the chosen action in EVPPI, that is reported.

**Prior art:** none found in 13 logged queries [P]. Hoosemans 2025 classified mixed response without a time-to-event analysis [C]. STRIDE is an image classifier [P].

**Weakest point:** one centre, labels with no documented criteria, and transport from a Russian clinic to "historical controls".

---

## 6. Track C-R question (treatment): measured input HR_CDKN2A

> **C-R. In IDH-wildtype GBM treated with RT+TMZ, what is the PFS hazard ratio for whole-gene CDKN2A zero-copy loss (ASCAT3) in TCGA from a 3-month landmark?**

**Data:**
- Strict TCGA cohort, n = 143 [F]: IDH-wildtype by IDH1/2 mutation calls, diagnosed ≥2005, RT = TRUE, TMZ = TRUE, ASCAT3 available.
- The landmark is 3 months from diagnosis. This is an assumption, because TCGA has no RT dates.
- Outcome: PFI. Note that PFI ≠ RANO PFS.
- Covariates: age, plus KPS and MGMT where present. MGMT is filled by multiple imputation, with the outcome in the imputation model.

**Precision:** minimum detectable HR = 1.72 at 80% power [F]. TCGA alone is expected to be inconclusive. That is stated.

**Use in C-S:** the posterior from the TCGA estimate weights the HR_CDKN2A grid. A flat prior over {1.0, 1.2, 1.4, 1.6} is the sensitivity analysis.

**External estimates, reported only, not pooled:**
- Ma 2020 [C]: RT+TMZ subset HR 2.02 (1.20–3.41). This used CDKN2A/B homozygous deletion by F1CDx, which is a different label.
- Kim 2026 [C]: ⚠, inconsistent within the paper.

**Weakest point:** small n, a proxy landmark, and PFI as the endpoint.

**Transport check, secondary:**
- The frozen Track A scorer (3eb67a2 [H]) runs on the strict TCGA RNA subset, n = 108 [F].
- Its calls are compared with ASCAT3 labels. This reports agreement only. ASCAT3 is a different workflow from AscatNGS [H], so the check does not update A's priors.

---

## 7. Novelty statement, with its limits

**Claimed:** a GBM-specific quantification of how control CDKN2A misclassification and progression-call error interact in external-control comparisons. The terms may cancel or add, and they may create non-proportional hazards.

**Not claimed:**
- that "a better classifier reduces bias" (that is textbook);
- that A beats other methods (it does not [H]).

**Searches still to run and log before the lock:**
- rwPFS measurement error with external controls;
- the SNO review PMC8893120;
- arXiv 2408.13409;
- Polley/Korn/Freidlin 2019 in full;
- Embase/Scopus, or a stated limit if no access.

If any of these shows the interaction analysis already done for GBM, the claim is reduced to "replication with GBM inputs".

---

## 8. Pre-declared result statements

| Result | Pre-declared meaning |
|---|---|
| R1 | For each (HR_CDKN2A, p_FP), which actions meet the constraints. The full table is the headline. |
| R2 | Whether the contamination term and the endpoint term cancel or add, and how far the analytic formula is off. |
| R3 | The EVPPI ranking of A, B and C-R inputs. |
| R4 | A's added value over "none" and over G and E. This is expected to depend on HR_CDKN2A: bias reduction ≈ 0.05 at HR 1.2 and ≈ 0.12 at HR 1.5 (section 3). |

**Honesty rules:**
- B and C-R are labelled **input estimates with uncertainty**, not findings.
- No retuning after any run.
- Every number cites an output file.

## 9. Lock and order

1. Write [X].
2. Count the first calls from dates only.
3. Run the section-7 searches.
4. Hash the inputs.
5. Commit, tag `integration-prereg-v10`, and push.
6. Run B and C-R in parallel.
7. Run the A transport check.
8. Pilot the C-S simulation, set n_sim, run the full grid, then EVPPI.
9. Write up.
