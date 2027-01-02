# Computational Glioblastoma Research

*Vihan Santhosh · independent researcher · Austin, Texas · December 2026*
Repo file guide: [REPO_GUIDE.md](REPO_GUIDE.md)

## Contents
1. [Overview](#1-overview)
2. [How every test is run](#2-how-every-test-is-run)
3. [Track A: tumor gene expression](#3-track-a-tumor-gene-expression)
4. [Track B: MRI growth forecasting](#4-track-b-mri-growth-forecasting)
5. [Track C: treatment-schedule simulation](#5-track-c-treatment-schedule-simulation)
6. [Integration: EARF](#6-integration-earf)
7. [Limitations](#7-limitations)
8. [Next steps](#8-next-steps)
9. [Questions for Dr. Rockne](#9-questions-for-dr-rockne)

---

## 1. Overview

**Research question**
Can imperfect tumor-tissue (gene) and MRI signals choose better glioblastoma treatment schedules, and how much should a schedule trust them?

**Hypothesis** *(locked Nov 14, 2026, before any EARF run)*
A controller that trusts signals only as much as real-data evidence supports (**EARF**) reaches simulated progression later than a controller that trusts every possible signal strength, and later than one that ignores signals.

**Project map**

| Track | Question | Type | Status |
|---|---|---|---|
| A | Do genes separate tumor core from edge, and predict TMZ response? | Real data | Done: weak signal |
| B | Can serial MRI forecast growth? Does DTI matter? | Real data + PDE simulation | Done: did not beat "no change" |
| C | Do adaptive schedules delay progression? | Simulation | Demo run below. Newer controller: small win in simulated patients only ([write-up](paper/trackc_writeup_2026-12-26.md)) |
| EARF | Does evidence-limited trust help? | Simulation | **Run December 2026: inconclusive, no clear benefit** ([result](paper/trackc_eval_result_2026-12-04.md)) |

**Main finding so far:** the real-data signals are weak. So a controller should not lean on them. That is why EARF exists.

![Figure 1](paper/professor_readme/figures/fig1_locked_tests.png)

*Figure 1. Locked real-data tests. A: core-vs-edge gene programs lose significance after adjustment (15 patients). B: my VIG forecaster vs 8 comparators (181 patients); it did not beat "no change." C: the MRI-to-biology link shrinks from training to the untouched test.*

---

## 2. How every test is run

1. Write the question, data, comparators and pass rule.
2. Lock the plan (dated commit + file hash).
3. Check code on synthetic data.
4. Run **once** on real data.
5. Report pass or fail. Keep failures.
6. Used cohorts are marked spent and never reused as tests.

---

## 3. Track A: tumor gene expression

**Question:** Does gene expression separate tumor core from infiltrating edge, and does a published score predict temozolomide (TMZ) response?

**Data:** Ivy GAP (8 donors) + Angers E-MTAB-5092 (7 patients), Yu 2020 (6 donors), HGCC (83 cell lines), recurrence pairs (21 patients).

**Method:** per-patient score difference vs 1,000 matched random gene sets → exact sign-flip test → re-test after removing hypoxia and neuron content. Whole donors held out.

**Results**

| Test | Pass rule | Result | Verdict |
|---|---|---|---|
| A1. Core vs edge (SenMayo, OXPHOS) | Significant after adjustment | Raw p = 0.0035 / 0.0024 → adjusted 0.37 / 0.67 | ❌ Fail |
| A2. Core-vs-periphery classifier | Win 5 of 6 donors | 4 of 6 | ❌ Fail |
| A3. 102-gene TMZ score | Ranks TMZ response | rho = −0.102 (CI −0.33 to 0.13) | ❌ Fail |
| A4. Recurrence scorer agreement | Flip rate ≤ 5% | 14.3% (CI 3.0–36.3%) | ⚠️ Inconclusive |

![Track A](paper/professor_readme/figures/trackA.png)

**Takeaway:** the core/edge effect is not shown beyond hypoxia and normal brain. That does not prove it is absent.
**Lesson:** random (not by-patient) splits inflated accuracy from 0.638 to 0.787.

---

## 4. Track B: MRI growth forecasting

**Question:** Can serial MRI forecast tumor growth, and does white-matter direction (DTI) change it?

**Model:** du/dt = ∇·(D(x)∇u) + ρu(1−u). D(x) comes from DTI, so cells spread faster along nerve fibers. Factor r stretches the tensor (r = 1 native, r = 10 strong).

**Results**

| Test | Data | Result | Verdict |
|---|---|---|---|
| B1. VIG forecaster vs 8 comparators | CFB-GBM + Warsaw (181 patients, 295 pairs) | MAE 1.1508 vs persistence 1.1538 (diff −0.003, CI −0.051 to 0.034). Best: Gompertz 1.1190 | ❌ Fail |
| Earlier LUMIERE test | 28 patients | Stopped: only 7 passed registration QC (need 25) | ⛔ Stopped |
| DTI direction on real forecasts | 105 patients | Dice difference −0.0004 | No gain |
| B2. PDE simulation (180 days) | 1 DTI tensor | Elongation 1.03–1.09 (isotropic) vs 3.13–3.79 (anisotropic); volume 5.8–6.4 mL in all | Shape changes, size does not |
| Cohort simulation | 103 simulated patients | Elongation +0.178 (p = 4e-19) | Shape changes |
| Inverse fits | 154 patients | D at a bound in 147; ρ at lower bound in 124 | D not identifiable |

![Figure 2](paper/professor_readme/figures/fig2_pde_growth.png)

*Figure 2. Same seed, 180 days, one saved patient DTI tensor (D = 0.1 mm²/day, ρ = 0.03/day). Isotropic tumors grow round. Anisotropic tumors grow along the fibers. Visible volume stays about the same.*

![Track B](paper/professor_readme/figures/trackB.png)

**Takeaway:** DTI may matter for *where* a tumor spreads, not *how big* it gets. Volume alone cannot pin down D.

---

## 5. Track C: treatment-schedule simulation

**Question:** With sensitive and resistant cells and noisy scans, does an adaptive schedule delay progression vs fixed schedules?

**Model**
- dS/dt = rS(1−S−R) − kuS
- dR/dt = r(1−c)R(1−S−R) − εkuR
- 28-day cycles, 5-day courses, max 12 courses over 1,456 days
- One noisy scan per cycle (noise sd 0.05 / 0.10 / 0.20)
- Progression = burden reaches 1.2× baseline
- Particle filter (500 particles) estimates burden and resistant fraction
- **Kill and resistance rates are assumed, not measured**

**Results** *(200 virtual patients × 2 noise replicates)*

| Schedule | Median days | vs every cycle (95% CI) | Courses |
|---|---|---|---|
| Every cycle | 588 | — | 11.4 |
| Every 4th cycle | 181 | −265 (−299 to −231) | — |
| Raw-scan on/off (Zhang 2017) | 555 | −59 (−78 to −40) | — |
| **Filtered on/off** | **608** | **+3 (−3 to +9)** | **10.7** |

![Figure 3](paper/professor_readme/figures/fig3_one_patient.png)

*Figure 3. One typical virtual patient (noise 0.10). Gold bars = 5-day courses. Every cycle: progression day 359, resistant cells take over. Raw-scan rule: stops after 2 courses, progression day 127. Particle-filter rule: takes a ~2.5-month holiday, then resumes, progression day 379.*

![Figure 4](paper/professor_readme/figures/fig4_200_patients.png)

*Figure 4. 200 virtual patients × 2 noise replicates. Left: fraction not yet progressed. Right: mean paired difference in days vs treating every cycle.*

**Takeaway:** the filtered rule is no different from treating every cycle, but uses about 6% fewer courses. Raw noisy scans make the rule stop too early.

**Earlier run (61 patients):** max dose ended with more resistant cells in 54/61. Adaptive never did, but ended with larger tumors, and 10/61 progressed earlier.

---

## 6. Integration: EARF

**Step 1. Do MRI features carry real biology?** All four locked checks failed.

| Check | Result | Verdict |
|---|---|---|
| TCGA (91 patients) | CV rho −0.07 to 0.07 | ❌ |
| Hu 2023 matched biopsies (25) | No signal | ❌ |
| CPTAC + Ivy GAP external (49) | rho 0.114, p = 0.229 (bar 0.25) | ❌ |
| UPENN-GBM survival | HR 0.869, one-sided p = 0.996 | ❌ |

Diagnosis: overfitting plus selection, not a code error.

**Step 2. EARF method**
- Same worst-case (minimax) controller.
- Its trust range comes from measured evidence, not all possible values:
  - gene → TMZ loading a ∈ {−0.279, −0.102, 0.081} (HGCC)
  - MRI → biology loading b ∈ {−0.127, 0.114, 0.343} (external test)
  - × 5 signal-quality levels = 135 models
- Compared vs full-range controller and no-signal controller on the same virtual patients.
- Pass rule: both lower CI bounds > 0, half-widths ≤ 14 days.
- Size: 317 worlds per group (from outcome-blind pilot), ~9,500 core-hours.

![Integration](paper/professor_readme/figures/integration.png)

**Status:** run December 2026, **inconclusive, no clear benefit** ([result](paper/trackc_eval_result_2026-12-04.md)).

---

## 7. Limitations

- Track C and EARF are **simulations with assumed rates**. No claim of patient benefit.
- Tracks use **different patients**. No patient-level gene-MRI link.
- **Small real-data tests.** Track A: 15 patients. Track B: ~50% power, so fail = "not confirmed."
- **EARF is partly circular** (same anchors build worlds and trust). A fixed strong-signal run checks this.
- The DTI tensor in B2 has FA ~0.87 (higher than real brain); voxel size assumed 2 mm. Anisotropic runs lost 1.5–2.3% mass to the solver clamp.
- Track C charts are a demo run (seed 20261201), not the frozen evaluation.

---

## 8. Next steps

1. Done: the frozen Track C + EARF test ran on the cluster and was inconclusive ([result](paper/trackc_eval_result_2026-12-04.md)).
2. Track B: find a fresh cohort of ~365 patients (80% power).
3. Track A: lock the protocol on CARE recurrence (42 of 59 eligible).
4. Use mentor feedback to anchor drug rates and imaging.

---

## 9. Questions for Dr. Rockne

1. D hit a bound in 147 of 154 volume-only fits. What imaging (e.g. T1-contrast + T2/FLAIR at two time points, or a scan spacing) makes D and ρ identifiable enough to beat "no change"?
2. What is a defensible way to anchor TMZ kill and resistance rates for glioblastoma?
3. Is there a small question your group would find useful that I could test on shareable data, or a supervised program for a high school student?

---

*Charts: `make_figures.py` plots numbers copied from locked-test records and the Dec 1, 2026 runs. Nothing recomputed.*
