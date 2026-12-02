# Glioblastoma: How Much Should a Treatment Schedule Trust Weak Signals?

*Vihan Santhosh, independent researcher, Austin, Texas. December 2026.*
Code: [github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy](https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy)

---

## 1. Research question

**If MRI and gene-expression signals about a glioblastoma are weak, does a treatment schedule that trusts them only as much as the evidence supports delay progression in simulation?**

## 2. Why it matters

Adaptive therapy changes the dose plan based on scans. It is only useful if the signals it reads are real. My real-data tests show the signals are weak, so a controller should not fully trust them.

## 3. Status

| Part | Status |
|---|---|
| Real-data checks (Tracks A, B, MRI→biology) | **Done.** All locked tests run once. Most failed (see table). |
| Treatment-schedule simulation, 200 virtual patients | **Done** (demonstration run). |
| Main test: EARF controller | **Locked Nov 14, 2026. Not run yet.** Needs ~9,500 core-hours on the Tufts cluster. |

## 4. Hypothesis (locked before any EARF run)

A controller that trusts molecular and MRI signals only as much as the measured evidence supports (**EARF**, Evidence-Anchored Reliability Fusion) will reach simulated progression later than:
- a controller that assumes every possible signal strength, and
- a controller that ignores the signals.

## 5. Key results

### Real-data tests (each plan locked before the outcome was seen)

| Test | Data (n) | Pass rule | Result | Verdict |
|---|---|---|---|---|
| Core vs edge gene programs | Ivy GAP + Angers (15 patients) | Significant after hypoxia/neuron adjustment | Raw p = 0.0035 / 0.0024 → adjusted p = 0.37 / 0.67 | Fail |
| Core-vs-periphery classifier | Yu 2020 (6 donors held out) | Beat logistic regression in 5 of 6 | 4 of 6 | Fail |
| 102-gene TMZ score | HGCC (83 cell lines) | Ranks TMZ response | rho = −0.102 (95% CI −0.33 to 0.13) | Fail |
| Recurrence scorer agreement | 21 patients | Flip rate ≤ 5% | 14.3% (CI 3.0–36.3%) | Inconclusive |
| VIG growth forecaster | CFB-GBM + Warsaw (181 patients, 295 pairs) | Beat all 8 comparators | MAE 1.1508 vs persistence 1.1538 (diff −0.003, CI −0.051 to 0.034) | Fail |
| MRI → mesenchymal state | CPTAC + Ivy GAP external (49) | rho ≥ 0.25 | rho = 0.114 (train 0.61) | Fail |
| MRI → survival | UPENN-GBM | HR < 1, one-sided p < 0.05 | HR 0.869, p = 0.996 | Fail |

![Figure 1](figures/fig1_locked_tests.png)

*Figure 1. A: gene programs differ between core and edge before adjustment, not after. B: my VIG forecaster versus persistence and the best comparator (Gompertz). C: the MRI-to-biology link shrinks from training to the untouched test, below the pass bar.*

### Simulation: treatment schedules (200 virtual patients, 2 noise replicates each)

| Schedule | Median days to progression | Paired diff vs every cycle (95% CI) | Mean courses |
|---|---|---|---|
| Treat every cycle | 588 | — | 11.4 |
| Every 4th cycle | 181 | −265 (−299 to −231) | — |
| Raw-scan on/off (Zhang 2017 rule) | 555 | −59 (−78 to −40) | — |
| **Filtered on/off (particle filter)** | **608** | **+3 (−3 to +9)** | **10.7** |

![Figure 4](figures/fig4_schedules.png)

*Figure 4. The filtered rule is no different from treating every cycle (CI crosses 0), but uses about 6% fewer courses. Acting on raw noisy scans stops treatment too early and does worse.*

## 6. Methods (short)

- **Every real-data test:** write the question, data, comparators and pass rule → lock it with a dated commit → check code on fake data → run once → report pass or fail. Used cohorts are never reused as tests.
- **Track A (genes):** patient-matched core/edge samples; each score compared to 1,000 random gene sets; exact sign-flip test; whole donors held out.
- **Track B (MRI):** tumor density follows a reaction-diffusion equation, du/dt = ∇·(D(x)∇u) + ρu(1−u). D(x) comes from diffusion MRI (DTI), so cells spread faster along nerve fibers.
- **Track C (schedules):** drug-sensitive (S) and resistant (R) cells compete for space. 28-day cycles, 5-day courses, max 12 courses. One noisy scan per cycle. Progression = burden reaches 1.2× baseline. A particle filter (500 guesses, updated each scan) estimates the true burden. **Drug kill and resistance rates are assumed, not measured.**
- **EARF:** the same worst-case controller, but the range of signal strengths it plans for comes from the measured real-data numbers above (135 candidate models), not from all possible values. 317 virtual worlds per group, sized by an outcome-blind pilot.

## 7. Limitations

- Track C and EARF are **simulations with assumed rates**. They show what follows from the model, not patient benefit.
- The tracks use **different patients**. No patient-level link exists between gene and MRI cohorts.
- Real-data tests are **small** (Track A: 15 patients; Track B test had ~50% power). A fail means "not confirmed," not "disproved."
- EARF is **partly circular**: the simulated worlds and the controller's trust settings use the same measured numbers. A fixed strong-signal run checks this.
- In volume-only fits, D hit a bound in 147 of 154 patients, so **D is not identifiable from volume alone**.
- Figure 4 is a demonstration run (seed 20261201), not the frozen evaluation.

## 8. Questions for Dr. Rockne

1. My volume-only fits could not identify D (at a bound in 147 of 154 patients). What imaging (e.g. T1-contrast plus T2/FLAIR at two time points, or a certain scan spacing) makes D and ρ identifiable enough to beat "no change" forecasts?
2. My schedule simulations use assumed TMZ kill and resistance rates. What is a defensible way to anchor them for glioblastoma?
3. Is there a small, well-defined question your group would find useful that I could test on shareable data, or a supervised program for a high school student?

## 9. Next steps

1. Run the frozen Track C and EARF test on the cluster; report against the locked rule.
2. Track B: find a fresh cohort of ~365 patients (needed for 80% power).
3. Track A: lock the protocol on the CARE recurrence cohort (42 of 59 patients eligible).
4. Use mentor feedback to anchor treatment rates and imaging choices.

---

## Appendix: extra detail

**Anisotropic growth (Track B).** On one saved DTI tensor, 180 days of simulated growth: isotropic tumors grew round (elongation 1.03–1.09); anisotropic tumors grew along fibers (elongation 3.13–3.79). Visible volume stayed similar (5.8–6.4 mL). Earlier cohort simulation: anisotropy raised elongation by +0.178 (p = 4e-19, n = 103). Real data: DTI direction did not improve forecasts (Dice difference −0.0004, n = 105). So DTI may matter more for *where* a tumor spreads than *how big* it gets. *Caveat: that tensor has fractional anisotropy ~0.87 almost everywhere, higher than real brain; voxel size not recorded (2 mm assumed).*

**Earlier adaptive-therapy run (61 patients).** Max-dose treatment ended with more resistant cells in 54 of 61; adaptive never did. But adaptive ended with larger tumors and 10 of 61 progressed earlier. This trade-off is why the rates need better anchoring.

**Lesson from Track A.** Splitting samples at random instead of by patient inflated a classifier's accuracy from 0.638 to 0.787. All later tests hold out whole donors.

**Figure sources.** Figures 1 and 4 chart numbers copied from my locked-test records and the Dec 1, 2026 simulation run; nothing was recomputed. Script: `make_figures.py`.
