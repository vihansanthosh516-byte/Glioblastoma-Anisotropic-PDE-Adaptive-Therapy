# Integration plan, loop 5 (2026-12-14): how many events and how accurate a CDKN2A label does an IDH-wt GBM prognostic study need — a closed-form answer, checked by simulation where the formula fails

**Status:** pre-lock draft. Not locked. No real input loaded into any bias model. = loop 4 (`integration_plan_loop4_2026-12-13.md`, kept unchanged) + section 0b (pre-lock decisions 2026-12-14); text below is amended where 0b changes it, each amendment marked [0b-Dn].

**Framing (fixed):** an **application** of standard power and misclassification methods to CDKN2A in IDH-wt GBM. No novelty claim is made for the events × accuracy table unless the simulation departs materially from the closed form (section 6.2). **Q3 uses no track data**; this is stated in the abstract.

**Evidence keys**
- **[H]** Track A handoff (Codex): `C:\Users\vihan\.codex\worktrees\a23\science\output\trackA_handoff_2026-12-13.json`, `...\paper\trackA_HANDOFF_2026-12-13.md` (locked counts only).
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`; **[C]** `paper/integration_citation_check_2026-12-13.md`; **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl`; **[D]** `output/trackB_dates_only_prelock_2026-12-13.json`.
- Track plans: `paper/trackB_plan_loop4_2026-12-13.md`, `paper/trackC_plan_loop4_2026-12-13.md`.
- **[S4]** this loop's searches (section 10).

## 0. What changed from loop 3
1. **Q3 is derived analytically first** (Schoenfeld with attenuated log HR); simulation only for differential error, death handling and non-collapsibility (red-team 1).
2. **MTAP IHC accuracy sourced** (snippet level); p16 row removed from the user-facing table (red-team 9; INT clinical fix 1).
3. **Transport τ** re-estimated with DerSimonian-Laird (within-study variance removed): τ ≈ 0.58, flagged unidentified with k = 3 (red-team 3).
4. **TCGA PFI false-event share** shown at fixed values {0, 0.10, 0.20, 0.30}, not integrated over a uniform (red-team 4).
5. **Dirichlet onset dropped**; three fixed onset scenarios (red-team 5).
6. **MGMT route** to differential PsP is a scenario with its conditional-independence assumption stated (red-team 6).
7. **Track A** confined to an appendix RNA-design scenario (red-team 7; logic fix 4).
8. **Q2 tipping** only for rows with extracted events and adjustment set (red-team 8, 10).
9. **PFS = progression or death**; PBA intervals include bias-parameter and sampling uncertainty; Q3 correction uses priors, with a misspecified-prior arm.
10. **Forking-path choices fixed** without looking at HR values (section 5.4).
11. Input-map table and population-transport table added (logic fixes 1, 5).

## 0b. Pre-lock decisions, 2026-12-14 (dated deviations from loop 4)
All decisions below were made on **synthetic data only**; no track result, outcome value or real input exists. Synthetic evidence: `output/integration_qba_synthetic_2026-12-14.json`; draft lock `paper/integration_lock_DRAFT_2026-12-13.md`.
- **D1 (deviation, 2026-12-14).** Loop 4 section 8 said lock "before any simulator code". The simulator and correction code (`src/integration_qba_*.py`) were written and validated on synthetic data before the lock. Logged; the lock manifest hashes the code as validated.
- **D2 (deviation, 2026-12-14).** The one-at-a-time "events 250" mechanism is impossible at the base n = 150; it runs at n = 370 (the plan's other n level).
- **D3 (decision, 2026-12-14).** B2 transport follows Track B's exhaustive section 9 (`paper/trackB_plan_loop5_2026-12-14.md`, rows a-f): row (a), 95% CI lower bound > 0.40, is **not** a transport row; every other row joins as the 4th transport row. Loop 4's "whatever its value" is removed (section 5.1 amended).
- **D4 (deviation, 2026-12-14).** The onset bin "> 26 w" is implemented as 26-52 w (piecewise uniform needs an upper edge).
- **D5 (note).** Section 6.2's attenuated HR is the t = 0 mixture of the label groups; the exact large-sample Cox limit at event fraction 0.73 is 0.001-0.016 larger on the log scale. The closed form stays as written; the simulation check (6.2 rule) covers the difference.
- **D6 (decision, 2026-12-14; pre-registered remedy).** On synthetic data at 1000 repetitions the corrected MLE failed the bias gate (16/23 within ±2 MCSE; upward small-sample bias at 110-203 events, absent at 1326 events). The corrected estimator is therefore defined as the **one-step bias-reduced MLE**: θ̃ = θ̂ + I(θ̂)⁻¹A(θ̂), A_r = ½ tr{I⁻¹(P_r + Q_r)} (Kosmidis & Firth 2009 bias-reducing adjustment; Cox-Snell first-order bias), with P_r = Σᵢ uᵢuᵢᵀuᵢᵣ and Q_r = Σᵢ Hᵢuᵢᵣ (= −Σᵢ jᵢuᵢᵣ, j the observed information) estimated from per-patient score contributions uᵢ and Hessians Hᵢ (central differences of the analytic score). SE: observed-information SE at θ̂ (first-order unchanged). This is a design choice made before any real data exist; it is not tuned to a result. The validation is re-run once on all 23 correctly specified mechanisms at 1000 repetitions; whatever the outcome, section 6.5's rule decides Q2.
- **D7 (decision, 2026-12-14; multiplicity rule, written before the re-run).** The bias gate over the 23 correctly specified mechanisms **passes** if (i) every mechanism has |bias| ≤ 2 MCSE, **or** (ii) with Holm step-down over the 23 two-sided z-tests (z = bias / MCSE) at familywise α = 0.05 no mechanism shows significant bias **and** no mechanism has |bias| > 0.05 on the log-HR scale. Otherwise it fails. The coverage gate (95% ± 2% per mechanism) is unchanged. The gates are not loosened after the re-run.
- **D8 (decision, 2026-12-14).** Track A input file: `C:\Users\vihan\.codex\worktrees\a23\science\output\trackA_handoff_2026-12-13.json`, SHA-256 `a98a39a1ae5e3a826e98122bbaf1253723f23808043f32ce62828f375f637f74`; counts read from keys `confusion.{tp, fp, tn, fn}` = 29, 8, 24, 1, cross-checked against `operating.sensitivity` and `operating.specificity` (numerator/denominator). The hash is part of the lock manifest.
- **D9 (decision, 2026-12-14).** Track C's export adds a covariate-only block (CDKN2A HD prevalence, MGMT by CDKN2A, age by CDKN2A; no outcomes) for section 6.1's covariate correlations.
- **D10 (decision).** Two-stage lock: (1) external OSF registration of this plan (REGISTRATION_URL); (2) the lock file is completed once the Track B/C export files exist and its SHA-256 manifest hashes plan, code, tests, the Track A handoff and both export files.
- **D11 (decision, 2026-12-14).** PBA Se/Sp priors are Jeffreys Beta(tp + 0.5, fn + 0.5) = Beta(29.5, 1.5) and Beta(tn + 0.5, fp + 0.5) = Beta(24.5, 8.5) from the Track A counts; 200 PBA draws. **Scope (to keep section 4 consistent):** these priors describe the RNA label, so they apply to RNA-labelled corrections (the appendix scenario) and to the PBA validation arm; DNA-labelled rows keep the fixed DNA grid {0.90, 0.95, 0.99} (5.5 of loop 3, enrolment table). In validation the main arm uses the same Beta concentrations re-centred on each mechanism's true Se/Sp; the misspecified arm is centred 0.05 lower (6.3).

## 1. Questions
> **Q3 (headline).** For a CDKN2A prognostic study in IDH-wt GBM, how many events and what label sensitivity/specificity are needed to separate HR 1.0 from 1.5, and 1.5 from 2.0, with 80% probability?
> **Q1 (forward).** How far, and in which direction, do exposure-label error and false early progression calls move a Cox HR (unadjusted; adjusted for correlated MGMT)?
> **Q2 (secondary, restricted).** For published rows with extracted events and covariate set only: what differential error would move the row to each TCGA-free reference?

## 2. Users and the decision
- **Trial teams enrolling on CDKN2A/MTAP loss** for MTAP-targeted (PRMT5/MAT2A-class) agents: NCT05275478 accepts MTAP deletion by NGS or MTAP loss by IHC; NCT05094336 accepts homozygous CDKN2A/MTAP loss or lost MTAP expression [C Round 4]. **Decision informed:** expected misclassified patients per 100 screened by the accepted assay. This is the most concrete user.
- **Meta-analysts** (Noack 2024 IPD [S2-1]): whether pooled rows have enough events to call between-study differences real. No published call for assay harmonisation was found ([S3], [S4]); Q3 is therefore framed as a methods/design aid, not a response to a stated clinical demand.
- **Not claimed:** grading or treatment change. WHO CNS5 uses CDKN2A HD for IDH-mutant astrocytoma grading, not IDH-wt GBM (Louis 2021, from knowledge, not re-read).

**Enrolment table (per 100 screened, prevalence 0.57; arithmetic):**
| Assay | Se / Sp | Source | Misclassified per 100 |
|---|---|---|---|
| MTAP IHC (trial assay), IDH-wt glioma | 94.1% / 98.3% | Pichardo-Rojas 2025 meta-analysis, Neurology, doi 10.1212/WNL.0000000000212425 (snippet [S4-1]) | 0.57×0.059 + 0.43×0.017 = 4.1 |
| MTAP IHC, gliomas | 92.3% / 97.5% | Dono 2025, PMC12199257 (snippet [S4-1]) | 0.57×0.077 + 0.43×0.025 = 5.5 |
| NGS / methylation-array CNV | grid {0.90, 0.95, 0.99} | no 2 × 2 found | grid |
Prevalence sensitivity 0.40 and 0.65. Prevalence 0.57 is from Noack 2024 abstract (TCGA overlap unknown; prevalence is a design input, not a reference HR — stated). A second independent prevalence source was not extracted (could-not-fix 3). p16 IHC (80.8/68.3 [C]) is moved to an appendix as "not the trial assay". The MTAP values are snippet-level; full-text check is lock step 2.

## 3. Direction of bias (unadjusted, binary exposure)
As loop 3 section 3 (non-differential exposure error and non-differential false events attenuate toward 0; false events more common in deleted tumours inflate). Adjusted-model signs with correlated MGMT are reported as findings. Reference: Lash, Fox & MacLehose 2021 (**not re-read**).

## 4. Input map (which output uses which track quantity)
| Output | Track A | Track B | Track C | Literature |
|---|---|---|---|---|
| Q3 (headline) | none | none | none | prevalence only |
| Enrolment table | none | none | none | MTAP IHC Se/Sp; prevalence |
| Q1 forward | appendix RNA scenario | B2 as one p_FP scenario (if row-matching passes) | C0 disagreement as a **lower bound on label error**, not an accuracy | Radbruch, transport rows |
| Q2-PFS | none | B2 (row-matching rule) | none | extracted rows |
| Q2-OS | none | none | C0 disagreement as lower bound only | extracted rows |
**There is no A→B→C chain.** The tracks supply parallel, optional inputs; the headline needs none of them.

**C0 wording rule:** between-caller disagreement d implies that at least one caller has error ≥ d/2 on the discordant set; it gives no bound on errors shared by all callers. It is never placed on an accuracy axis.

**B2 row-matching rule (frozen):** B2 is used for a PFS row only if the row (i) used RANO or mRANO-type criteria, (ii) gave TMZ chemoradiation, (iii) counted progression from the first post-RT scan. Rows failing any item use the transport prior instead. Applied at lock to every PFS row; results listed.

## 5. Inputs
### 5.1 Transport of PsP share (same denominator)
Radbruch 9/79 [C], Kong 23/73 [R], Linhares 10/42 [R] (Kong and Linhares unverified at primary source). Logits −2.05, −0.78, −1.16; within-study variances 0.125, 0.063, 0.131 (1/a + 1/b). **DerSimonian-Laird (arithmetic):** weights 8.0, 15.9, 7.6; pooled logit −1.20; Q = 8.6 (df 2); C = 19.6; τ² = (8.6 − 2)/19.6 = 0.34; **τ ≈ 0.58**. With k = 3, τ is not identified; Q3/Q1 are reported under τ ∈ {0, 0.58, 1.0} (fixed values) and under a weakly informative half-normal(0, 1) that does not reuse these studies. Burdenko B2 is added as a 4th row unless its 95% CI lower bound exceeds 0.40 (Track B loop-5 section 9 row a), and only if it passes Track B's provenance-independent inclusion [0b-D3].

### 5.2 TCGA PFI false-event share
No data anchor this. Shown at fixed values {0, 0.10, 0.20, 0.30}, every PFI output labelled "prior-driven". Radbruch's 9/79 (RANO, after the 12-week window) is not combined with early onset bins.

### 5.3 Onset of false events
Three fixed scenarios (> 26 w bin implemented as 26-52 w [0b-D4]): early-heavy (70/20/10% in ≤ 12 w / 12-26 w / > 26 w), base (50/30/20), late (20/30/50). All assumed. Onset is unidentified; stated.

### 5.4 Fixed choices (no HR values consulted)
- Hsu: only the composite row exists with an identified model → used only in the definition-mismatch scenario; the 1.500 row is dropped.
- Ma PFS: full-cohort 1.57 primary, RT+TMZ 2.02 sensitivity.
- Kim-Asan PFS: used only if n, events and covariates are extracted at lock; otherwise dropped.
- Burdenko B2: 4th transport row (5.1).
- Compute: time a 50-repetition pilot of the base case; if projected total > 48 CPU-hours, run the 25 core mechanisms only. Logged.

### 5.5 Differential PsP via MGMT (scenario)
k_CDKN2A = combination of PsP-by-MGMT (Burdenko, MGMT known 64/100 [D]) and the TCGA CDKN2A-MGMT association (covariates only). **Assumption stated:** PsP independent of CDKN2A given MGMT. The TCGA correlation is ranged from 0 to its observed value; CI widths from both steps propagated by simulation. Called a scenario, never "measured"; untestable without a joined cohort.

### 5.6 Population transport
| Source | IDH | Treatment | Endpoint criteria | Mismatch handling |
|---|---|---|---|---|
| CPTAC (A) | IDH-wt GBM | mixed | none used | appendix only |
| Burdenko (B) | IDH-negative | RT (TMZ not recorded) | dataset labels | row-matching rule 4 |
| TCGA (C) | IDH-wt by mutation | RT+TMZ subset | CDR OS/PFI | PFI prior-driven |
| Ma 2020 | IDH-wt | per paper | per paper | extracted at lock |
| Hsu 2022 | IDH-wt | per paper | composite exposure | mismatch scenario 5-15% (assumed) |

## 6. Method
### 6.1 Simulation model
True X; X* by Se/Sp; age, MGMT, KPS with TCGA covariate correlations (no outcomes). **PFS = first of progression or death** (death is an event). Time-to-progression with death competing is a sensitivity endpoint only. False events at p_FP with onset per 5.3. OS differential error defined at a **fixed horizon** (24-month death status), so Se_d/Sp_d is well-defined under censoring.

### 6.2 Q3 closed form (computed now) and simulation check
Schoenfeld events: D = (z₀.₉₇₅ + z₀.₈)² / (p(1 − p) · (ln HR₁ − ln HR₀)²). With z-sum 1.96 + 0.84 = 2.80 (squared 7.85) and p = 0.57 (p(1 − p) = 0.245):
- HR 1.0 vs 1.5: 7.85 / (0.245 × 0.405²) = 7.85 / 0.0402 ≈ **195 events** (perfect labels).
- HR 1.5 vs 2.0: 7.85 / (0.245 × 0.288²) = 7.85 / 0.0203 ≈ **387 events** (perfect labels).
With misclassification, ln HR is replaced by the attenuated ln HR* (computed numerically from Se, Sp, prevalence; cf. Cheng et al. 2010 Ann Epidemiol on sample size under misclassification, and Bang et al. 2013 PMC3780447 on misclassified binary exposure in Cox models — both **snippet-level**). The closed-form table over Se/Sp {0.80, 0.90, 0.95, 0.99} × the two HR pairs is the **primary Q3 output**. Simulation is reported only as departures from it, for: differential error (±50%), PFS false events (5.2 values), covariate adjustment (non-collapsibility). **Rule:** if all simulated cells are within ±10% of the closed-form events, the abstract says "the simulation confirms the standard formula"; departures > 10% are the only findings.

### 6.3 Q3 criterion (formal)
Decidable at E events if P(two-sided 95% corrected-HR CI under HR_low excludes HR_high) ≥ 0.80, marginal over the bias-parameter priors; also reported at the 10th and 90th prior quantiles. The corrected estimate is the one-step bias-reduced MLE [0b-D6]. Correction uses **priors** for Se/Sp/p_FP (Se/Sp: Jeffreys priors from Track A counts for RNA labels, fixed DNA grid otherwise [0b-D11]; 200 draws) (centred on truth in the main arm; **misspecified arm** centred 0.05 lower in Se and Sp than truth). PBA intervals: per iteration draw bias parameters, correct, then add a normal draw with the sampling SE (Lash et al. approach); 2.5/97.5 percentiles.

### 6.4 Estimand of corrected HR
Conditional log-HR given {age, MGMT, KPS} at the TCGA covariate distribution. Simulation reports its gap from the marginal HR. Published rows are corrected **only if their adjustment set is extracted**, with the simulation matched to that set; otherwise an unadjusted-scenario shift is shown as an illustration, not a corrected HR.

### 6.5 Validation (ADEMP)
25 core mechanisms + 16 pairwise corners as loop 3, **plus** the Q3 grid extremes (min/max events × worst/best accuracy × prevalence 0.40/0.65 = 8 corners) so every reported Q3 corner is validated. 1000 repetitions (MCSE of coverage 0.007). Gates as loop 3, except the bias gate, which uses the multiplicity rule of [0b-D7]. Events 250 runs at n = 370 [0b-D2]. Q3 cells outside validated conditions are flagged.

### 6.6 Q2 (restricted)
Only rows with extracted events and adjustment set. Present OS rows: Ma 2020 (events not yet extracted). If no row qualifies at lock, Q2 is not run and this is reported. Winner's-curse output is dropped (circular for the only OS reference). R5 equivalence margin dropped; R5 is a concordance table only.

### 6.7 Benchmark
Closed form (6.2) is the first benchmark; then deterministic QBA, PBA, E-value (VanderWeele & Ding 2017, not re-read), single-parameter tipping. The "sign-aware" and "same-patient caller check" columns of loop 3's comparison table are **removed** as unsupported distinctions.

## 7. Outputs and sentences
- **Q3:** "Under standard formulas, separating HR [a] from [b] with 80% power needs about [E] events at Se/Sp [s]; simulation [confirms / departs by x% under (condition)]. This uses no study data."
- **Enrolment:** "With MTAP IHC (Se 94.1%, Sp 98.3%, one meta-analysis), about 4 of 100 screened IDH-wt patients would be misclassified at 57% prevalence."
- Q1, Q2 sentences as loop 3, each with "under the stated grids".
**Minimum deliverable:** closed-form Q3 table + enrolment table; neither depends on any track or extraction.

## 8. Exposure and registration
| Data | Exposure | Rule |
|---|---|---|
| Burdenko | author saw crude counts; B2-by-MGMT is new analysis of exposed data; its role (scenario 5.5 only) fixed now | not confirmatory |
| TCGA portals | unknown | **all corrected-TCGA outputs labelled exploratory** (committed now) |
| Published HRs | all read | analysis not blind to them |
Lock: SHA-256 manifest of this plan, grids, criteria and sentences (code written before the lock: deviation [0b-D1]); two-stage lock [0b-D10]: external OSF registration first, then the lock file with the manifest once Track B/C exports exist. Tag `integration-prereg-loop5`.

## 9. Weakest points
1. Q3 is a standard power calculation; novelty only if simulation departs.
2. MTAP IHC accuracy is snippet-level, from gliomas broadly in one source.
3. Transport τ unidentified (k = 3); PFI false-event share prior-driven.
4. Few published rows with extracted events; Q2 may not run.
5. Differential PsP by CDKN2A unmeasured (scenario only).
6. Tracks do not drive the headline.

## 10. Prior art and searches
- [S3-4] (loop 3): SIMEX for event-time error (Oh 2017/2018, PMC5810403), STRATOS guidance; snippet.
- [S4-1] Firecrawl 2026-12-13, MTAP IHC surrogate accuracy in glioma: 6 results (Dono 2025; Satomi 2021, IDH-mutant Se 88% Sp 98%; Pichardo-Rojas 2025; Maragkou 2023; Gundogdu 2024 Se 88%).
- Cheng 2010, Bang 2013, Van Rompaye 2012, Schoenfeld 1983: named by reviewers/red team; **not read** this loop.
- PubMed/Europe PMC counts (Dodd 2008, Meier 2003, MC-SIMEX survival, CDKN2A IDH-wt meta-analyses): E-utilities attempt **blocked** by the session permission system.
**Claim:** application only. Unverified: full reads above; whether any CDKN2A meta-analysis already discusses assay heterogeneity as measurement error.

## 11. Could not fix
1. Database hit counts and full-text reads (E-utilities blocked; Firecrawl snippets only).
2. Event counts and model covariates for Ma, Hsu, Kim-Asan (need full texts).
3. Second IDH-wt prevalence source.
4. Track A partial-identification Sp range: [H] says to carry the 13 mixed calls as unresolved but does not give their reference status, so the range cannot be computed here; Codex owns it.
5. User answer on TCGA portal exposure (default "exploratory" applied).
6. Verification of Kong, Linhares, Abbasi values at primary source.
7. NGS-vs-FISH/MLPA CDKN2A 2 × 2.
