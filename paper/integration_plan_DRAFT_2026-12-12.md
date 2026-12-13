# Integration-first plan for Tracks A, B, C — DRAFT v1 (2026-12-12, Claude)

Status: DRAFT. Not yet reviewed by the skeptic passes. No outcome data opened.
Sources: 9 literature and data reader reports (2026-12-12). Most of them read abstracts, so every literature number here is **[verify]** until a skeptic checks it.

## 0. Integration goal (written first; every track is built backwards from it)

> **At the first suspicious MRI after chemoradiation in IDH-wildtype GBM, should the team act now or rescan, and when? And does the tumor's CDKN2A status change that answer?**

Why this goal:
- **It is a real daily decision.** 20-30% of new enhancement after chemoradiation is pseudoprogression (PsP). There is no consensus on the rescan interval (PMC10605145 [verify]).
- **No one has a calibrated decision policy.** Published work only describes the PsP / true-progression (TP) mix.
- **It uses all 3 tracks as a chain.** No track needs the same patients as another:
  - **A** gives the probability that a tumor has CDKN2A whole-gene zero-copy loss, from RNA, when DNA is missing.
  - **B** gives how reliable a progression call is at each time after radiation, measured on real follow-up labels.
  - **C** gives how CDKN2A status changes progression and survival hazards on real outcome data. It then runs the decision model, calibrated on HPC, that combines A + B + C.

Output: a rescan / act rule for each CDKN2A stratum, plus the **value of knowing CDKN2A**:
- RNA triage (Track A) vs DNA for everyone vs no test, measured as expected value of information (EVPI / EVSI) and decision-curve net benefit.

If the CDKN2A strata give the same best rule, that is the answer: CDKN2A does not change this decision. That is still a usable result, because the rule itself remains.

## 1. Track A (in progress by Codex; question fixed by the user)

**Question:** can bulk RNA flag primary GBM specimens to send for DNA confirmation of whole-gene CDKN2A zero-copy loss?

**What it must hand to the integration:**
- calibrated p(CDKN2A HD | RNA) per specimen;
- sensitivity, specificity and PPV at the locked workload, with confidence intervals;
- a frozen scoring script that can run on CGGA / other RNA cohorts. This lets Track C use soft labels where DNA is missing.

## 2. Track B (progression) — candidate B-P1

**Question:** at each follow-up after chemoradiation, how likely is it that a "progression" call is true progression, given the time since RT, the call history, MGMT and IDH? Does a trajectory-aware model call progression earlier and more correctly than RANO-style confirmation rules?

**Data (unspent):**
- Burdenko-GBM-Progression, 179-180 patients.
- `data/external/burdenko_clinical.csv` is on disk. It has `Response_1st_fup` to `Response_10th_fup`, follow-up dates, RT start and end dates, MGMT, IDH, and death date.
- Imaging is NOT on disk; `data/external/burdenko` is empty. v1 uses the labels plus dates only. v2 adds MRI features if access allows. [verify access terms]

**Truth:** the later-resolved status of each first "progression" call. It counts as confirmed if later follow-ups or death confirm it; it counts as PsP if it reverts to stable or response without a change of therapy. [verify label meanings in the TCIA docs]

**Baselines:**
- a single-scan call taken at face value;
- the RANO 2.0 confirmation rule (repeat scan within 12 weeks after RT);
- mRANO;
- an MGMT-based prior (Balaña 2017).

**Method candidate:** a multi-state / interval-censored model of the true state over time, fit on the dev split. Its output is P(TP | history) at each scan.

**External check:** RHUH-GBM (40 patients, RANO progression with PsP excluded). Note that RHUH is marked "exposed" in our ledger [verify how].

**Hands to the integration:** the PsP vs TP probability curve over time since RT, the reversal rate of single calls, and the confirmation-delay distribution.

**Weak points:**
- Labels are clinical calls, and the reference standard is the same team's later calls (circularity).
- n is about 180, and only some patients have an early event.

## 3. Track C (treatment) — two parts

**C-R (real data):** does CDKN2A HD modify progression and survival under standard TMZ / RT in IDH-wt GBM?
- Use landmark or time-varying analysis to avoid immortal-time bias.
- Data: TCGA (CN + RNA + OS / PFI + chemo_tmz_days), GLASS (paired), CGGA (RNA + OS + TMZ flag + MGMT; CDKN2A by WES where available, else Track A's soft label).
- This hole is real: published cohorts conflict (HR 1.57, 2.19, 1.73, TCGA null), and nobody has pooled IDH-wt data with one deletion definition.
- Baselines: no-CDKN2A model, MGMT-only, the Japan 3-group rule.

**C-S (calibrated simulation, HPC, about 9,500 core-hours):** the decision model for the integration goal.
- Inputs are measured: B's PsP / TP curves, C-R's CDKN2A-stratified hazards, and A's triage accuracy.
- **Calibration gate before any policy run.** The model must reproduce:
  - PsP about 20-30%;
  - about 71% of PsP after 4 months;
  - OS PsP 16.6 vs TP 11.6 months;
  - overall median OS about 15 months;
  - TMZ completion rates.
  [all verify]
- If calibration fails, fix the model first. Never run policies on a failed calibration.
- Policies to compare: fixed 8 weeks, every 2-3 cycles, RANO confirmation, symptom-triggered, and the optimized rule.
- **Fix the 2026-12-04 bugs first:** use the same controller across arms, use out-of-grid truths, and report the fixed-schedule arms.

## 4. Biggest holes in this draft (to be attacked)

1. Burdenko access, and what its response labels really mean.
2. CDKN2A may not change PsP / progression timing at all. Then the integration reduces to "CDKN2A has no value for this decision". That is honest, but weak.
3. Track A's output is about DNA confirmation, not treatment. Its link to C depends on C-R finding a real CDKN2A effect.
4. Prior art for "rescan interval optimization under PsP" and "CDKN2A and pseudoprogression" is not yet searched in full.
