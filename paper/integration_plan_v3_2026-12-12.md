# Integration plan for Tracks A, B, C — v3 (2026-12-12)

Replaces v2. Built from 9 literature/data reports, 4 checks of v1 and 2 checks of v2. Status: DRAFT for scored review. No model fit, no outcome statistic.

Notation:
- ✔ = checked against the primary source.
- [open] = not yet resolved. Must be closed before lock.

**Exposure note.** A design-level label inventory of Burdenko was taken on 2026-12-12: counts of labels, reversals and deaths only. Every Track B rule below is fixed before any modelling.

---

## 0. Integration goal: a population-level policy analysis with transported inputs

> **For IDH-wildtype GBM after chemoradiation:**
> (i) What is the probability that a first "progression" call is contradicted within 12 weeks? Give it by time since RT, with death as a competing event.
> (ii) Which confirmation policy keeps the rate of wrong "act" decisions on pseudoprogression (PsP) at or below **10%**, at the lowest expected cost in delay and scans? Give the answer as a function of the ratio of delay harm to wrong-switch harm.
> (iii) How large must a biomarker's effect on the probability of true progression at a first call be to change the policy? How large is CDKN2A's estimated effect, by DNA, compared with that threshold?

**What this is.** A policy analysis, NOT a per-patient decision. No patient belongs to all three tracks. Each track supplies a parameter. The parameters come from different populations:

| Track | Population |
|---|---|
| A | Specimens with RNA and no DNA result |
| B | Burdenko, Russia, 2014-2020 |
| C-R | TCGA, USA, TMZ era |

So the decision model runs **separately on each source's inputs** and reports whether the best policy agrees. The sources are never pooled.

**How CDKN2A enters the model (one mechanism, stated).** CDKN2A changes the probability that a first call is true progression. This is the *prior odds of true progression at a call*. It does not change the PsP biology. C-R estimates CDKN2A's effect on progression hazard from a fixed landmark. C-S converts that into a shift of the prior odds at a call through the model's progression process. The conversion is a stated assumption, and a sensitivity analysis covers it.

---

## 1. Track A (fixed by the user; Codex runs it)

**Question:** can bulk RNA prioritize primary GBM specimens for DNA confirmation of whole-gene CDKN2A zero-copy loss?

**Handoff to the integration:**
- calibrated p(zero-copy | RNA);
- locked sensitivity, specificity and PPV, plus DNA tests saved, each with CI;
- a frozen scorer.

**How C uses A:** only in output (iv) below, the value of RNA triage in the population that has RNA but no DNA result. That population fraction is a sourced input, set at [open: find a published estimate of CDKN2A testing coverage]. Until it is sourced, it is varied from 10% to 60%.

**Sealed data:** the CPTAC confirmatory cohort PDC000446 is never touched by B or C.

**Note for Codex** (Track A's own business, not changed here): GDC's AscatNGS covers only 12 TCGA-GBM cases. Confirm which workflow CPTAC uses.

---

## 2. Track B (progression): reliability of a first progression call

**Data:** Burdenko-GBM-Progression clinical CSV.
- 180 patients, CC BY 4.0 ✔, on disk.
- Labels and dates only. The images are under NIH controlled access ✔, so they are not used.

**Primary estimand B1.** For each patient's first progression call at time t after RT end, the cumulative incidence of a contradicting later label within **12 weeks** of the call:
- Death within 12 weeks is a competing event.
- Patients are censored at the last scan.
- A call counts in the estimate only if at least 12 weeks of follow-up or death follows it.
- t is grouped into 3 pre-set bins: **<12 weeks, 12-26 weeks, >26 weeks** after RT end.

**Secondary estimands:**
- **B2:** bounded PsP fraction.
  - Lower bound: explicit "pseudo progression" labels, plus reversals never followed by progression.
  - Upper bound: all reversals.
  - The bounds are wide because there is no therapy-change column. This is stated.
- **B3:** delay to a confirming call under each policy.

**Model.**
- A multistate model starting at **RT end for all 178 patients** with RT dates. This avoids selecting only patients who survived to a call.
- States: no call → called → {confirmed, contradicted}; death is absorbing from every state.
- Visit timing:
  - report the distribution of scans per patient;
  - weight by inverse visit intensity;
  - add a sensitivity analysis restricted to protocol-window scans (about 3 weeks and 2-3 months after RT end ✔).
- MGMT is missing in 85 patients. Use multiple imputation (m = 20, with all model variables). Complete-case analysis is the sensitivity analysis.
- Compound labels map to the first-named label. A sensitivity analysis uses the other mapping.

**Prediction comparison (secondary, honestly framed).** Does a call-history model predict which calls are contradicted better than these 4 rules?
- face value;
- the RANO 2.0 confirmation rule;
- the mRANO rule;
- an MGMT rule built as Balaña 2017 specifies. Among MGMT-methylated tumours, the OR is 3.48 for PsP vs early progression (95% CI 1.61-7.56) ✔.

The score is agreement with the clinic's own later labels, not truth.
- Validation: repeated patient-level cross-validation (10x5), plus the .632+ bootstrap and calibration curves.
- This is internal validation only. No external set has comparable labels: RHUH excludes PsP.

**Precision check, before any fit.** n ≈ 96 first calls; with p ≈ 0.4, the 95% CI half-width per bin is about ±0.17-0.2 with about 25-35 calls per bin. Report this before any fit. If any bin has fewer than 20 eligible calls, merge it with its neighbour (rule fixed now).

**Prior art.** All of these are image classifiers. None models call histories, contradiction or confirmation delay from labels.
- Guo & Mirzaei, Cancers 2026;18:36 ✔: per-timepoint deep learning on Burdenko.
- Gomaa, Sci Rep 2025 ✔: 59 Burdenko patients, AUC 0.75.
- STRIDE, arXiv 2610.08848 ✔: image-pair 3-class classifier, macro AUC 0.816. [open: check the full text for any modelling of reversals.]

**Handoff to C-S:**
- B1 by bin, with CIs;
- B2 bounds;
- the B3 delay distribution.

**Weak points:**
- Labels come from one clinic with no documented criteria.
- There is no therapy-change field.
- n ≈ 96 events.
- It is one center.

---

## 3. Track C (treatment)

### C-R: CDKN2A zero-copy loss and progression after standard RT + TMZ (real data)

**Population:**
- TCGA-GBM, IDH-wildtype. IDH is defined by **IDH1/2 mutation calls** (cBioPortal PanCancer Atlas MAF ✔). G-CIMP is used only as a sensitivity analysis.
- TMZ era: diagnosis in **2005 or later**, with RT + TMZ recorded. Report the n.
- Exclude any case that overlaps CPTAC PDC000446 [open: run the case-ID check].

**CDKN2A label:**
- Primary: GDC **ASCAT3** gene-level total copy number = 0 (SNP6) ✔.
- Sensitivity analyses: ABSOLUTE LiftOver, and ASCAT2.
- This is NOT the same assay as Track A's label. That is stated.

**Landmark and outcome:**
- Landmark at **6 months from diagnosis**. This approximates the end of RT + early adjuvant treatment; the offset is an assumption, because TCGA has no RT dates.
- Outcomes: PFI from the landmark (primary), and OS (secondary). Patients must be event-free at the landmark.
- Model: Cox, adjusted for age, KPS where present, and MGMT where present. MGMT is missing → multiple imputation.

**Inference:**
- Report the HR with its 95% CI.
- **The minimum detectable HR is pre-computed and reported** before the analysis. Rough guide: about 300 events → MDHR ≈ 1.38 at 80% power, two-sided α = 0.05.
- A null result is called **"inconclusive below MDHR"**, never "equivalent". Equivalence at ±1.25 would need about 700 events, which TCGA cannot supply. Stated.
- The CDKN2A × TMZ interaction is not estimable: almost no untreated patients remain in the TMZ-era population. It is dropped.

**Benchmarks:**
- Noack 2024 IPD meta-analysis (about 212 IDH-wildtype, HR about 1.5-1.6, reconstructed from published curves) ✔.
- Hsu 2022: HR 2.19 ✔.
- Ma 2020: HR 1.57 ✔.
- Japan 2021: TCGA null ✔.

**Why it is still worth doing:** it is the first estimate with one array-based zero-copy definition, true IDH calls, the TMZ era and a landmark. It gives C-S its CDKN2A input with honest uncertainty.

### C-S: PsP-aware confirmation-policy model (decision analysis)

**Structure.** A Markov decision model starting at a first progression call. The true state is true progression or PsP. Policies:
- act now;
- rescan at 4, 6, 8 or 12 weeks;
- the RANO 2.0 confirmation rule;
- a CDKN2A-stratified rule.

**Inputs:**
- B1, B2 and B3, from B.
- The CDKN2A HR, from C-R.
- Literature values:
  - utilities: progression-free 0.74, progressive disease 0.73 (Garside, via PMC3813411 ✔; weak and old);
  - delay harm per week, and wrong-switch harm: [open: no published value found]. These are **not fixed**. The output is a **threshold map** over the harm ratio, from 0.1 to 10, on a log grid. That is the honest answer when the harms are unknown.

**Calibration gate (sanity check).** The model must reproduce all of these before any policy output:
- PsP 29.1% of new enhancement (Hoosemans 2025, 51/175) ✔;
- about 71% of PsP after 4 months ✔;
- OS 16.6 months for PsP vs 11.6 months for true progression ✔;
- Balaña 2017 PsP 21.9%, early progression 27.3% ✔.

Matching these does not validate the utilities. That is stated.

**Outputs:**
1. **Threshold map:** the best policy for each (harm ratio, B1 reversal probability) pair. The ≤10% wrong-act constraint is marked on it.
2. **EVPPI**, by the Strong regression method. It shows which input is most worth measuring next.
3. **Biomarker threshold:** the minimum shift in the odds of true progression at a call that changes the policy. CDKN2A's C-R estimate and its CI are plotted against it.
4. **Value of Track A triage:** the expected value of RNA triage vs DNA testing for everyone vs no testing, in the DNA-missing population. The missing fraction is varied as described above.
5. Steps 1-4 are run **separately** on B-only inputs and on literature-only inputs. Report whether they agree.

**Compute.**
- Probabilistic sensitivity analysis with 10⁵ draws.
- EVSI for a future study of reversal rates, using nested Monte Carlo on HPC. This is the one place the HPC budget is justified.
- The old 12-04 simulator is retired.

**Prior art:**
- Ji 2021, Neuro-Oncology 23:837 ✔: parametric-PFS MRI schedule by risk group, with no PsP.
- HK-GBM, ESMO Asia 2023 603P ✔: 15% event-rate schedule; PsP not mentioned. [open: get the full abstract.]
- No PsP-aware act/rescan decision model was found. No value-of-information study for CDKN2A was found.
- Wording to use: "PsP-aware confirmation policy". Do not use "first optimized schedule".

---

## 4. What "solved" means

| Track | Deliverable | Still a result if... |
|---|---|---|
| A | Locked RNA triage on sealed CPTAC | (Codex) |
| B | First fixed-window, competing-risk contradiction CIF for first progression calls on an open cohort, by time since RT | the history model ties the rules |
| C-R | CDKN2A HR with a harmonized definition, true IDH status, TMZ era and landmark, plus the MDHR | it is null: reported as "inconclusive below MDHR" |
| C-S | Threshold map, EVPPI ranking, biomarker threshold | CDKN2A sits below the threshold, which itself tells future biomarkers how large an effect they need |
| Integration | One policy analysis that uses A, B and C, run per source | inputs disagree: the disagreement is then the finding |

## 5. Pre-registration items, all fixed above

- Estimands: B1, B2, B3, C-R HR, outputs 1-5.
- Bins and the merge rule; window 12 weeks; landmark 6 months; IDH definition; CDKN2A definition and its sensitivity variants; missing-data method.
- Wrong-act cap 10%; harm-ratio grid; validation scheme.
- Sealed-data list.
- Still to close before lock: the [open] items above (testing-coverage source, CPTAC overlap check, STRIDE full text, HK-GBM full abstract).

## 6. Rules

- The 7 gates apply.
- Never fabricate. Every number cites an output file. The weakest point goes next to each result.
- No retuning on locked data.
- Spent cohorts and PDC000446 are untouchable.
