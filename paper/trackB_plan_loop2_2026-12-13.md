# Track B plan, loop 2 (2026-12-13): how often is a first "progression" label after chemoradiation not final, in one open cohort?

**Status:** draft for scored review. Not locked. No outcome analysis has been run. No per-patient response, progression or survival value was opened to write this plan. Replaces `trackB_plan_loop1_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`
- **[C]** `paper/integration_citation_check_2026-12-13.md` (primary sources opened)
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl` (research notes; UNVERIFIED items stay unverified)
- **[S1]** searches from loop 1 (logged in loop-1 plan section 9)
- **[S2]** searches run for this loop (logged in section 10). Items from [S2] are **search-snippet level** unless marked "read".

## 0. What changed from loop 1 (short)
- Label rules rewritten as an exact regex and a full vocabulary mapping table, with unit tests (section 4). The loop-1 contradiction rule contradicted itself.
- A RANO-exact estimand (B1-RT, anchored at RT end, 12-week window) is added beside the call-anchored B1.
- The headline estimand is chosen by a decision table written now, keyed to the label-provenance answer (section 8). The structural "which estimand carries the signal" check is removed from the pre-lock step.
- The integration input is frozen now as **B2**, whatever B's values turn out to be.
- Hard minimums, IPCW form, weight truncation, death-bound gap range, data-cut definition and a Turnbull sensitivity analysis are fixed.
- A pre-written interpretation table maps every value range to a sentence, relative to published figures, with no threshold verdict.
- Prior art widened (Ellingson 2017 mRANO, LUMIERE, classic PsP incidence studies). The novelty claim is narrowed further.
- A named outside user and decision (trial statisticians choosing confirmation-scan rules beyond 12 weeks) replaces the internal-only user.

## 1. Question

> In IDH-negative glioblastoma after chemoradiation, in one open cohort (Burdenko-GBM-Progression):
> **B1** how often is the first visit labelled "progression" followed within 84 days by a non-progression label;
> **B1-RT** the same, restricted to first calls made within 84 days of RT end (the RANO 2.0 window);
> **B2** what share of first suspicious visits carry a pseudo progression label?

These are **estimates with intervals**. No hypothesis test and no threshold verdict is made.

## 2. Users and the decision they make

**Outside user 1: trial statisticians and response-assessment committees writing confirmation-scan rules.**
- The decision: whether a progression call made **after** 12 weeks post-RT needs a confirmation scan before it counts as a PFS event.
- Context (verified [C item 13]): RANO 2.0 requires confirmation only within 12 weeks of RT, citing PsP "in up to 30%-40% of patients" in that window. The loop-1 RANO 2.0 read [S1-a] states that the supporting comparison study found confirmation useful in the first 3 months after RT but not at other times.
- mRANO (Ellingson et al. 2017, PMC5398984, [S2-2], snippet read): about 50% of patients show changes suggesting early progression within 1 month of chemoradiation, about half of them PsP; mRANO required confirmation scans more broadly than RANO 2.0 now does (per the AJNR RANO 2.0 guide snippet, [S2-2]).
- So the live dispute is the size of late (> 12-week) reversal. Radbruch 2015 found some PsP among flagged scans after 12 weeks (2/17 at 4 months, 1/9 at 7 months) [C item 2]; Hoosemans 2025 reported 71% of PsP after 4 months [C item 1].
- What this study gives them: the > 84-day stratum of B1 and the B1-RT estimand, with intervals, from open data. This is **one data point** in that dispute, not a basis for a rule change on its own.

**Outside user 2: modellers who need a PsP prior.** The integration plan of this project is one; any PFS-bias or decision model that uses a PsP rate is another. B2 has the same denominator type as Radbruch 2015 and Linhares 2013 (PsP among suspected progression).

**What does NOT follow:** no change to patient care, no statement about individual patients, no claim of a validated rate for other centres.

## 3. Data (verified facts only)

- **Source:** Burdenko-GBM-Progression clinical CSV, TCIA, CC BY 4.0, DOI 10.7937/E1QP-D183 [R]. Images are controlled-access and are **not** used.
- **Columns** [R]: `Response_1st_fup` ... `Response_10th_fup`, `Anonym1st_fup` ... `Anonym10th_fup`, `AnonymEnd of RT`, `AnonymDate of surgery`, `IDH1/2`, `MGMT`, `AnonymDeath`, `AgeAtStudyDate`, `Sex`.
- **Label vocabulary (9 values)** [R]: response; stable; progression; pseudo progression; distant progression; "response, pseudo progression"; "response, distant progression"; "stable, distant progression"; blank.
- **Rows:** 180 rows; 178 have a first follow-up date and label; visits with a date fall from 178 (visit 1) to 5 (visit 10) [R].
- **Primary population:** n = 100, key `burdenko.RT_end_and_IDHneg_and_followup_after_RT` [F2]. **Exact inequality:** the code that produced this key is quoted verbatim into the lock file. It is not quoted here because it was not re-opened this loop (see section 15, could-not-fix 3). The intended rule is: `AnonymEnd of RT` not blank AND IDH1/2 = negative AND at least one follow-up date strictly after `AnonymEnd of RT`. If the quoted code differs from this sentence, the code wins and the difference is logged.
- **MGMT:** reported for 94 of 180 (57 negative, 37 positive) [R]; count inside n = 100 unknown until the pre-lock script.
- **Death:** `AnonymDeath` filled for 78 of 180 [R]. Blank is not documented as "alive".
- **Dates:** shifted, intervals preserved [R]. **Data-cut date (fixed now):** the maximum of all dates recorded in the CSV.
- **No treatment-change field** [R].
- **Label provenance undocumented** [R]. A direct search for a data descriptor found none on TCIA [R]; the [S2] search did not find a journal descriptor either (search log, section 10). Logged as a negative search, not as proof that none exists.

## 4. Label rules (exact, fixed now)

Labels are lower-cased and whitespace-collapsed first.

**Regex definitions**
- `PROG_WORD = (?<!pseudo )\bprogression\b` (progression not preceded by "pseudo ")
- `DIST = \bdistant progression\b`
- `PSP = \bpseudo progression\b`
- `NONPROG = \b(stable|response)\b`

**Full mapping table** (P = counts as a progression call; S = counts as a first-suspicious-visit member; Ps = counts as PsP for B2; X = counts as a contradiction when it follows a call)

| Label | Primary rule (first-named) | | | | Any-match rule | | | |
|---|---|---|---|---|---|---|---|---|
| | P | S | Ps | X | P | S | Ps | X |
| progression | yes | yes | no | no | yes | yes | no | no |
| distant progression | no | no | no | no | yes | yes | no | no |
| pseudo progression | no | yes | yes | yes | no | yes | yes | yes |
| response | no | no | no | yes | no | no | no | yes |
| stable | no | no | no | yes | no | no | no | yes |
| response, pseudo progression | no | no | no | yes | no | yes | yes | yes |
| response, distant progression | no | no | no | yes | yes | yes | no | no |
| stable, distant progression | no | no | no | yes | yes | yes | no | no |
| blank | not a visit | | | | not a visit | | | |

Rules in words:
- A **contradiction** is a later labelled visit that matches `NONPROG` or `PSP` and does **not** match `PROG_WORD` (under the any-match rule also does not match `DIST`). Under the primary rule only the first-named part is read.
- "Distant progression" followed by "progression" is never a contradiction.
- **Unit tests (fixed now):** one test per row of the table, for each rule, plus tests that "pseudo progression" does not match `PROG_WORD` and that "progression" does. The script will not run unless all 18+2 tests pass.
- The headline uses the primary rule. The any-match rule is always shown beside it.

## 5. Estimands

**B1 (co-primary, estimation).** Time zero = date of the first visit with P = yes after RT end ("first call"). CIF of first contradiction at t = 84 days. Competing event: death with a recorded date. Censoring: last labelled visit. Estimator: Aalen-Johansen; 95% CI by log(-log) transform; bootstrap (B = 2000, seed 20261213) as a check.
- **Calls with no later labelled visit** are censored at t = 0. They add nothing to the Aalen-Johansen estimate. Their count is reported in the flow diagram, and they are included in the tipping bounds and the B-naive reconciliation (section 6).
- **B1 is an upper bound on PsP-driven reversal**, because a reversal can also follow a new treatment, which the data cannot see.

**B1-RT (co-primary, estimation; new).** Same as B1, but only first calls dated within 84 days after `AnonymEnd of RT`. This matches the RANO 2.0 confirmation window exactly. The > 84-day calls form **B1-late** (exploratory stratum).

**B2 (co-primary, estimation).** Among patients whose first visit with S = yes after RT end exists ("first suspicious visit"), the share with Ps = yes at that visit. Clopper-Pearson 95% CI. Reported under both label rules.

**How the co-primaries are read together.** All three are estimates with intervals. No test is made, so no multiplicity adjustment applies. Which one is the headline sentence is fixed by section 8, not by the values.

**Strata comparison (hypothesis-generating only).** B1-RT vs B1-late: CIF risk difference at 84 days with a bootstrap CI. Gray's test is reported as a descriptive p-value only. Shown only if each stratum has ≥ 15 first calls.

**B-naive (descriptive).** Share contradicted among first calls with ≥ 84 days of follow-up or a death. Reconciliation line: total first calls = (calls with ≥ 84 days or death) + (calls censored before 84 days, including those censored at 0).

## 6. Censoring, irregular visits and death

- **Right-endpoint dating (primary).** A contradiction is dated at the visit where it is first seen.
- **Bounds.** Early assignment (midpoint of the gap before that visit) and late assignment (right endpoint). A gap spanning day 84 is counted inside the window in the early bound and outside in the late bound.
- **Interval-censored sensitivity (new).** A nonparametric interval-censored competing-risks CIF (Turnbull-type, as implemented in an established package, chosen and named in the lock file), with each contradiction known only to lie between the previous visit and the visit where it is seen. Reported beside the primary. **Why right-endpoint stays primary:** with few events the interval-censored estimator can be unstable, and the early/late bounds already show the range the timing can move. If the interval-censored estimate falls outside the early/late bounds, this is reported as a flag.
- **Informative censoring.** (i) IPCW, fixed form: logistic model for "censored before 84 days" with covariates age (linear) and time from RT end to call (linear), plus MGMT as a three-level factor (methylated, unmethylated, missing). No covariate selection. Weights truncated at the 1st and 99th percentiles. Effective sample size (Kish) reported. **If first calls < 40, IPCW is reported as a sensitivity result only and flagged unstable.** (ii) Tipping bounds: all censored-before-84-days calls reverse vs none reverse.
- **Blank death dates.** Bound 1: all blanks alive, censored at last visit. Bound 2: each blank-death patient with no labelled visit for more than G days before the data cut is given a death at last visit + 1 day, as a competing event. G is run at 90, 180 and 365 days. There is no published basis for one value of G, so all three are reported. **Reading rule:** if B1 under any bound differs from Bound 1 by more than 0.10, the abstract says "sensitive to missing death data".

## 7. Hard minimums (fixed now)

| Condition (from pre-lock counts) | Action |
|---|---|
| First calls < 20, or expected contradictions cannot reach 10 (from counts only, see below) | No CIF, no IPCW, no strata. Report counts of calls and B2 with exact CIs only. |
| First calls 20-39 | CIF reported; IPCW sensitivity only; no strata comparison unless each stratum ≥ 15 |
| MGMT missing in > 30% of first calls | MGMT dropped from IPCW; age and time-to-call only |
| B2 denominator < 20 | B2 reported as counts with exact CI, flagged as very imprecise |

"Expected contradictions" is not computed from outcomes. The rule uses calls with ≥ 84 days of follow-up (a date count) × 0.25, a planning rate below the low end of the 30-40% literature range. This keeps the rule outcome-blind.

## 8. Label provenance and the headline decision (fixed now)

Before the lock, ask the dataset authors (by the TCIA contact route, sent by the user, not by an agent) which criteria were used, who assigned labels, and whether labels were assigned at the time of each visit or later. Wait 14 days.

| Provenance answer | Headline estimand | Abstract sentence template |
|---|---|---|
| Labels assigned at each visit (prospective) | B1-RT, then B1 | "Among first progression calls made within 12 weeks of RT, [x]% (95% CI) were followed by a non-progression label within 84 days; for all first calls the figure was [y]%." |
| Labels assigned later with knowledge of follow-up (retrospective) | B2 | "Of first suspicious visits, [z]% (95% CI) were labelled pseudoprogression by the dataset's readers. Reversal of progression labels (B1) measures label inconsistency, not clinical reversal." |
| No reply in 14 days | B1-RT and B2 with equal weight | "Label timing is undocumented. [B1-RT] and [B2] are both reported; clinical interpretation depends on how labels were made." |

The abstract states the provenance case in its first results sentence in every case.

## 9. Pre-written interpretation table (fixed now, no verdict)

Reference range: RANO 2.0 "up to 30%-40%" early PsP [C item 13]; Radbruch 2015 9/79 = 11.4% among flagged patients [C item 2]; Abbasi 2017 meta-analysis 36% (33-40) [R].

| Point estimate | Sentence used |
|---|---|
| < 0.10 | "Below the Radbruch 2015 flagged-patient figure and well below the RANO 2.0 30-40% range." |
| 0.10 - 0.25 | "Near Radbruch 2015 and below the RANO 2.0 30-40% range." |
| 0.25 - 0.30 | "Between Radbruch 2015 and the RANO 2.0 range." |
| 0.30 - 0.40 | "Within the RANO 2.0 30-40% range." |
| > 0.40 | "Above the RANO 2.0 30-40% range." |

The sentence is always followed by: "The 95% CI was [a, b]; definitions differ from every comparator (table, section 11)." If the CI spans two or more rows, the abstract says the result "does not distinguish" between those rows. For B1-late, the reference is Radbruch's beyond-12-week counts (2/17, 1/9, 0/8) [C item 2].

## 10. Prior art and search log

### 10.1 Table

| Work | What it measured | Unit | Time-to-event / competing death | Open data | Status |
|---|---|---|---|---|---|
| Brandes 2008 [C item 3] | psPD among enlarging lesions on first MRI: 32/50 | single centre | no | no | read via [C] |
| Taal 2008 | PsP incidence | single centre | no | no | not extracted; dropped from comparators |
| Linhares 2013 [R] | PsP among early progressors: 10/42 (Macdonald), 2/15 (RANO) | 70 patients | KM for OS only | no | [R] |
| Radbruch 2015 [C item 2] | PsP among ≥25% enhancement increase: 9/79; by month 6/45, 2/17, 1/9, 0/8 | 79 flagged | no | no | read via [C] |
| Abbasi 2017 [R] | pooled PsP incidence 36% (33-40) | meta-analysis | no | no | [R] |
| Ellingson 2017 mRANO (PMC5398984) [S2-2] | about 50% early changes at 1 month after CRT, about half PsP | review/guideline | no | no | snippet only |
| Youssef et al. (RANO 2.0 ref 9) [S1-a] | confirmed vs unconfirmed PFS, PFS-OS correlation | trial + clinical cohorts | PFS-OS | no | read via RANO 2.0 text |
| Abrouk 2018 (PMID 29404682) [S1-b] | statistical note on PsP in trials | n/a | unknown | n/a | **not read** |
| Hoosemans 2025 [C item 1] | 71% of PsP after 4 months | 175 patients | no | no | read via [C] |
| LUMIERE (Suter 2022, PMC9755255) [S2-3] | expert RANO ratings for selected follow-up scans, 91 patients | open | not a reversal analysis in the snippet | **yes** | snippet; whether any LUMIERE paper reports label reversal **not checked** |
| Young 2011 | PsP incidence | | | | **not retrieved** |

### 10.2 Search log
- [S1] loop-1 searches (PubMed, Firecrawl) as logged in the loop-1 plan.
- [S2-1] Firecrawl web, 2026-12-13, "CDKN2A homozygous deletion IDH-wildtype glioblastoma overall survival meta-analysis hazard ratio": 8 web results (Track C topic; listed here for completeness).
- [S2-2] Firecrawl web, 2026-12-13, "Ellingson 2017 modified RANO mRANO confirmation scan pseudoprogression Neuro-Oncology": 5 results; on topic: PMC5398984 (mRANO), AJNR RANO 2.0 guide (ajnr.org/content/45/12/1846), Duke scholars RANO 2.0 record.
- [S2-3] Firecrawl web, 2026-12-13, "LUMIERE dataset longitudinal glioblastoma RANO rating per timepoint Scientific Data": 5 results; LUMIERE paper PMC9755255, figshare collection 5904905, code repository; arXiv 2509.06511 describes "616 longitudinal MRI scans from 91 glioblastoma patients" with RANO ratings for consecutive scan pairs.
- [S2-4] Firecrawl web, 2026-12-13, "pseudoprogression misclassification bias progression-free survival hazard ratio simulation glioblastoma biomarker": 8 web results; none on label reversal rates in open data (titles included PsP predictor and ML-distinction studies).
- **Not run (could not fix this loop):** Europe PMC and Google Scholar with hit counts; forward citations of Wen 2023, Youssef and DOI 10.7937/E1QP-D183; the 2 unresolved PubMed titles; full reads of Abrouk 2018 and Ellingson 2017. These are lock steps (section 14).

### 10.3 Contribution (narrow)
- **B2 is a replication-type estimate.** PsP share among flagged visits is a well-reported quantity (Brandes, Linhares, Radbruch, Abbasi). B2 adds one open-data value.
- **B1 / B1-RT / B1-late** apply a standard competing-risks estimator, anchored at the first call, to an open cohort. Within the searches logged so far (incomplete), no study reported this exact quantity. That is **not** a claim of "first", and it is **not** a new method.
- **Unverified after searches:** whether any LUMIERE or Burdenko-based paper reports label reversal; whether Abrouk 2018 or Ellingson 2017 already estimate reversal with time-to-event methods; Europe PMC coverage.

## 11. Comparators (context, not matched)

| Source | Numerator / denominator | How it differs |
|---|---|---|
| Radbruch 2015 [C] | 9/79 | adjudicated PsP; flagged-scan cohort |
| Linhares 2013 [R] | 10/42 (Macdonald), 2/15 (RANO) | 6-month stability definition |
| Brandes 2008 [C] | 32/50 | first MRI only |
| Balaña 2017 [C] | 56 PsP, 70 early progression (n = 256); 56/126 = 44.4% is our arithmetic | assumes PsP + early progression = suspected group |
| Abbasi 2017 [R] | 36% (33-40) | pooled; window not restricted |

B2 has the **same type of denominator** as Radbruch and Linhares; the definitions differ. B1 matches none of them.

## 12. Precision (planning; outcome-free)

- Counts of first calls are not known; they need the response labels and were not opened this loop.
- **Planning, binomial (optimistic):** 50 calls, rate 0.40 → ±0.14; 30 calls → ±0.18; 20 calls → ±0.21.
- **Censoring makes this optimistic.** Before the lock, a simulation (fixed code, seed 20261213, 2000 runs) draws contradiction and death times at rates 0.10, 0.25 and 0.40 and applies the **observed visit-date pattern** (dates only, no labels) as censoring. It reports the expected Aalen-Johansen 95% CI half-width at 84 days. That figure replaces this section in the lock file.
- **Follow-up support (dates only):** the pre-lock script reports how many first-call candidates (using the date grid only: patients with any visit after RT end) have a visit ≥ 84 days after their first post-RT visit. This shows whether the window is supported without reading labels.

## 13. Prior exposure (disclosed)
- Before the v2 plan, a design check across all 180 rows found 96 patients with any progression label, 40 of them with a later non-progression label. These counts are **author-reported and not in an output file**. They are not cited as data. A script re-derives them at lock into `output/trackB_exposure_2026-12-13.json`; that requires reading labels and is therefore a lock step, not done now.
- The 84-day window came from RANO 2.0, not from these counts.
- Because of this exposure the study is **not confirmatory**. No verdict is made.

## 14. Replication path
- **LUMIERE** (91 patients, expert RANO ratings, open; PMC9755255 [S2-3]) is the named replication cohort. [R] records that LUMIERE was used earlier in this project, so a LUMIERE estimate would be an **exposed, non-blind replication**, labelled as such. Whether its ratings allow call anchoring (per-pair ratings vs per-visit) is checked from its documentation before use.
- UCSF-PDGM and RHUH-GBM were **not checked** for longitudinal labels this loop.
- **Population comparability.** Burdenko: one Russian centre, IDH-negative, RT recorded, TMZ not recorded, retrospective labels of unknown criteria [R]; visit spacing is not fixed and thins quickly (178 → 5 dated visits by visit 10 [R]). RANO trial populations have protocol-fixed scan intervals (often 8 weeks) and central reads. So B estimates a **routine-care label pattern**, not a trial-read rate. This is written in the abstract limitations.

## 15. Lock steps (in order)
1. Quote the n = 100 inequality from the producing code into the lock file.
2. Write and pass the label unit tests (section 4).
3. Pre-lock script, dates and denominators only, writes `output/trackB_prelock_counts_2026-12-13.json`: first calls (overall, ≤ 84 days, > 84 days from RT end), calls with zero later visits, B2 denominator, MGMT-known count, Bound 2 counts at G = 90/180/365, follow-up support count. Counting first calls requires reading whether a cell is a progression label; this is the denominator, not the reversal outcome, and is disclosed.
4. Precision simulation (section 12).
5. Exposure JSON (section 13).
6. Read Abrouk 2018 and Ellingson 2017; run and log Europe PMC, Scholar and forward-citation searches; update section 10.
7. Provenance email by the user; record reply or 14-day non-reply.
8. Freeze script; SHA-256 of script and inputs; tag `trackB-prereg-loop2`; push.
9. External timestamped registration (OSF or AsPredicted) is a **required** step if the user approves an account. If not, the plan states "self-registered by git tag only".
10. Run once. No retuning. Deviations log.

## 16. Weakest points (stated next to any result)
1. One centre; label criteria, reader and timing undocumented.
2. No treatment-change field: B1 is an upper bound on PsP reversal.
3. Death dates blank for most rows; handled by bounds.
4. Small and still unknown number of first calls; wide intervals expected.
5. Prior exposure to crude counts; not confirmatory.
6. Replication only in an exposed cohort (LUMIERE).
