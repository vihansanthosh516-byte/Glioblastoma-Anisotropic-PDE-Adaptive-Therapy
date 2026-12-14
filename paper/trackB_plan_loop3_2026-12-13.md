# Track B plan, loop 3 (2026-12-13): an outcome-blind audit of progression-label trajectories after chemoradiation in one open glioblastoma cohort

**Status:** draft for scored review. Not locked. No outcome analysis run. No per-patient response, progression, pseudoprogression or death value was opened to write this plan. Two new scripts read **dates and covariates only** (asserted in code: no `Response_*` or `AnonymDeath` column is loaded). Replaces `trackB_plan_loop2_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[D]** `output/trackB_dates_only_prelock_2026-12-13.json`, written by `src/trackB_dates_only_prelock.py` (new, dates/covariates only)
- **[P]** `output/trackB_precision_projection_2026-12-13.json`, written by `src/trackB_precision_projection.py` (new, arithmetic only, no data)
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`; producing code `src/integration_feasibility_v2.py`
- **[C]** `paper/integration_citation_check_2026-12-13.md`
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl` (unverified items stay unverified)
- **[S2]** loop-2 searches (loop-2 plan section 10.2); **[S3]** searches run for this loop (section 10.2). Snippet level unless marked "read".

## 0. What changed from loop 2
1. **Reframed honestly.** The main product is now an *open-data label-trajectory audit* plus an open-data PsP share (B2). The clinical claim about late confirmation scans (old "user 1") is **conditional**: it is made only if the late stratum reaches a pre-set precision (section 2). Otherwise it is descriptive only.
2. **n = 100 verified.** The inequality is quoted from code and n is re-derived by a new dates-only script [D].
3. **Outcome-blind facts now computed [D]:** MGMT coverage, visit counts, visit gaps, follow-up support. These fix several rules now instead of at lock.
4. **Precision projection now [P]**, with a minimum-n rule and CI half-widths.
5. **B1 event defined exactly**, with a sustained-reversal sensitivity rule and new unit tests (P, P, stable; P, stable, P).
6. **Interpretation table restricted to B2.** B1 gets no PsP-incidence comparison.
7. **Symmetric bounds** and a **composite estimand** that keeps every first call in the denominator.
8. **IPCW specified as time-varying weights in a weighted Aalen-Johansen**, with a named implementation.
9. **Freeze order fixed:** regex, mapping, tests and counting script are hashed and tagged **before** any label cell is read.
10. **Exposure note and no-reply sentence order fixed now.**
11. **New prior-art searches logged [S3]**, including papers that already use Burdenko labels.

## 1. Question

> In IDH-negative glioblastoma after chemoradiation, in the open Burdenko-GBM-Progression cohort:
> **B2 (primary)** what share of first suspicious post-RT visits carry a "pseudo progression" label?
> **B1 (co-primary, descriptive-estimation)** after the first visit labelled "progression", how often does a later visit within 84 days carry a non-progression label?
> **B1-late (conditional)** the same, for first calls made more than 84 days after RT end.

All are estimates with intervals. No hypothesis test and no threshold verdict.

## 2. Users, and when each claim is allowed

**User A: anyone using the Burdenko labels as ground truth** (verified to exist: at least three ML papers train or benchmark on them, section 10.1). The audit tells them how often a "progression" label is later contradicted by the dataset's own later labels. This is a dataset-quality result and is valid **whatever the label provenance**. This is the safe primary audience.

**User B: modellers needing a PsP prior.** B2 has the same denominator type (PsP among suspected progression) as Radbruch 2015 (9/79 [C item 2]) and Linhares 2013 [R]. The integration plan is one such user.

**User C (conditional): trial statisticians writing confirmation-scan rules after 12 weeks.** RANO 2.0 requires confirmation only within 12 weeks of RT, citing PsP "in up to 30%-40% of patients" (verified, PMC10860967, [C item 13], re-seen in [S3-2] snippet). A claim aimed at this user is made **only if both** hold at lock:
- (a) labels are documented as assigned at each visit (section 8), and
- (b) B1-late has ≥ 40 first calls with ≥ 84 days of follow-up.

**Why (b):** at 40 calls the exact CI half-width at rates 0.1-0.4 is 0.10-0.16 [P]; at 20 calls it is 0.15-0.22 [P], which spans two or more bands of any plausible interpretation. Below 40, B1-late is reported as counts only and **no** clinical sentence is written.

**Outcome-blind evidence that (b) may fail [D]:** in the n = 100 population the first post-RT visit falls at a median of 20.5 days after RT end (IQR 16.75-27), 94 of 100 have their first post-RT visit within 84 days, and 76 have any visit more than 84 days after RT end. So most first calls (whenever they happen) are likely early, and the late stratum is likely small. This is stated before any label is read.

**Precedent for User C (honest status):** only RANO 2.0 itself is verified. A trial protocol, FDA/EMA guidance or RANO working-group statement naming late reversal as an open question was **not found** (could-not-fix 2). Until one is cited, User C is called "potential" in any write-up.

**What does NOT follow:** no change to care, no statement about individual patients, no rate claimed for other centres.

## 3. Data (verified)

- **Source:** Burdenko-GBM-Progression clinical CSV, TCIA, CC BY 4.0, DOI 10.7937/E1QP-D183 [R]. 180 patients treated 2014-2020 at one centre (TCIA wiki summary, [S3-1] snippet). Images not used.
- **Columns** (header read this loop): `Response_1st_fup`…`Response_10th_fup`, `Anonym1st_fup`…`Anonym10th_fup`, `AnonymEnd of RT`, `AnonymStart of RT`, `AnonymDate of surgery`, `AnonymDate of topometric MRI`, `IDH1/2`, `MGMT`, `AnonymDeath`, `AgeAtStudyDate`, `Sex`, `AnonymStudyDate`.
- **Primary population, exact rule (quoted from `src/integration_feasibility_v2.py`, lines 139-143):**
  `rt = pdate(b["AnonymEnd of RT"])`; `after = any(pdate(b[fup]) > rt for each follow-up date column)`; `idhneg = b["IDH1/2"].fillna("").str.lower() == "negative"`; key = `rt.notna() & idhneg & after`; dates parsed with format `%m/%d/%y`.
  **Re-derived n = 100 [D]**, matching [F2].
- **MGMT inside n = 100 [D]:** negative 42, positive 22, "?" 1, blank 35. So 36% missing or unusable.
- **Visits inside n = 100 [D]:** post-RT visits per patient median 3 (range 1-10); 17 patients have only one post-RT visit; visit gap quartiles 56.25 / 77.5 / 98.5 days (226 gaps).
- **Follow-up support [D]:** 64 of 100 have a visit ≥ 84 days after their first post-RT visit. This is an upper bound on calls with 84-day follow-up, because first calls happen at or after the first visit.
- **Data-cut date (fixed now) [D]:** the maximum follow-up date in the CSV, 2006-07-12 on the shifted scale.
- **Label vocabulary (9 values)** [R]. **No treatment-change field** [R]. **Label provenance undocumented** [R]; see section 8.

**Consequence of the visit gap (new):** the median gap (77.5 days) is close to the 84-day window. A contradiction can only be seen at the next visit, so B1 at 84 days is close to "was the next visit non-progression". This is stated in every write-up, and is why the sustained-reversal rule (section 5) is added.

## 4. Label rules (exact; frozen by hash before any label cell is read)

Lower-case and collapse whitespace first.
- `PROG_WORD = (?<!pseudo )\bprogression\b`; `DIST = \bdistant progression\b`; `PSP = \bpseudo progression\b`; `NONPROG = \b(stable|response)\b`.
- The full mapping table from loop 2 (section 4 there) is kept unchanged for both rules (primary first-named, any-match).
- **Unit tests (fixed now):** one per table row per rule (18), the two regex tests, and four new sequence tests for the B1 event (section 5): `P,P,stable` → event at visit 3 under primary and under "before re-confirmation" = no event; `P,stable,P` → event at visit 2 under primary, not sustained; `P,stable,stable` → sustained event; `P,distant progression` → no event.
- **Which rule wins:** primary is the headline. **If primary and any-match differ by more than 0.05 on any co-primary, both are co-headline** in the abstract with equal prominence.

## 5. Estimands

**B2 (primary).** Among patients with a first post-RT visit with S = yes ("first suspicious visit"), the share with Ps = yes at that visit. Clopper-Pearson 95% CI. Both label rules.

**B1 (co-primary).** Time zero = first post-RT visit with P = yes ("first call").
- **Event (exact):** the first labelled visit after the call that has X = yes, **whatever labels come later**. Dated at that visit (right endpoint).
- **Sensitivity event 1, "before re-confirmation":** X = yes before any later P = yes; a re-confirming P ends follow-up as a competing "confirmed" event.
- **Sensitivity event 2, "sustained reversal":** two consecutive X = yes visits, or one X = yes visit ≥ 56 days after the call. Separates single-visit label noise from sustained reversal.
- Competing event: recorded death. Censoring: last labelled visit. Estimator: Aalen-Johansen at 84 days; log(-log) CI; bootstrap B = 2000, seed 20261213, as a check.

**Composite estimand (new; keeps every first call).** Categories at 84 days: reversal; confirmed progression (later P); death; no informative later visit. Reported as four shares of **all** first calls, with exact CIs. This answers the "conditional on a later visit" problem without modelling.

**B1-late (conditional, section 2).** First calls > 84 days after RT end. **B1-early** = first calls ≤ 84 days.

**Strata comparison (descriptive only).** Shown only if each stratum has ≥ 20 first calls. Next to the risk difference the table always reports, per stratum: median visit gap after the call, share with no later visit, share with a recorded death within 84 days. **Pre-stated:** if any of these differs between strata by more than a factor of 1.5, the comparison is labelled "not interpretable: follow-up differs".

**B-naive (descriptive)** with the reconciliation line from loop 2.

## 6. Censoring, death and timing (symmetric bounds)

- **Timing bounds:** early (midpoint of the preceding gap) and late (right endpoint, primary).
- **Interval-censored sensitivity:** nonparametric maximum-likelihood CIF for interval-censored competing risks (Hudgens, Satten and Longini 2001 method; **not re-read**). No package was verified this loop. Rule fixed now: at lock, one package implementing this estimator is named and tested on a toy example with a known answer; if none passes, this sensitivity is dropped and the drop is logged. The early/late timing bounds remain in every case.
- **IPCW (specified):** split follow-up after each call into 28-day intervals; pooled logistic model for "censored in this interval" with covariates age (linear) and interval index (natural spline, 3 df). MGMT is **not** used: it is 36% missing in the population [D], above the 30% rule (rule from loop 2 now triggered by an outcome-blind count). Time from RT to call is **not** used (it defines the strata). Weights = inverse cumulative probability of remaining uncensored, time-varying, truncated at 1st/99th percentiles. Applied to the at-risk sets in a weighted Aalen-Johansen using R `survival::survfit` with counting-process data `(tstart, tstop, event-factor)`, `id`, and `weights` (supported by survfit for multi-state data per package documentation; **to be confirmed by a unit test at lock**). Kish effective n reported. If first calls < 40, IPCW is sensitivity only.
- **Censoring tipping bounds (symmetric):** pessimistic = all censored-before-84-days calls (including those censored at t = 0) are non-reversals; optimistic = all of them are reversals.
- **Blank death (symmetric):** Bound 1 all alive; Bound 2 (pessimistic for B1) blank-death patients with no visit for > G days before the data cut get death at last visit + 1 day; **Bound 3 (optimistic, new)** the same patients are counted as reversals. G ∈ {90, 180, 365}.
- **One table, every bound, every direction.** All bounds, IPCW, timing bounds, interval-censored, label rules and sensitivity events go in one table regardless of direction. If any differs from the primary by > 0.10, the abstract says "sensitive to [named assumption]".

## 7. Minimums (fixed now)

| Condition | Action |
|---|---|
| First calls with ≥ 84 days follow-up < 20 | No CIF; composite shares and counts with exact CIs only |
| Expected events (calls with ≥ 84 d follow-up × 0.25) < 15 | Same as above (raised from 10) |
| First calls 20-39 | CIF reported; IPCW sensitivity only; strata only if each ≥ 20 |
| B1-late first calls < 40 | B1-late counts only; no clinical sentence (section 2) |
| B2 denominator < 20 | Counts with exact CI, flagged very imprecise |

**Precision now [P]:** B2 half-width at rate 0.3 is 0.237 (n 15), 0.212 (n 20), 0.173 (n 30), 0.150 (n 40), 0.118 (n 64), 0.096 (n 96). Upper bound on calls with 84-day follow-up is 64 [D]; at 64 calls and rate 0.3 the binomial half-width is 0.118, and censoring makes the real CIF interval wider. The full censoring simulation (dates-only, using the visit pattern in [D]) remains a lock step.

## 8. Label provenance and headline (fixed now)

**Public information (checked this loop):** the TCIA wiki calls the data "a systematic data collection from 180 patients … treated … between 2014 and 2020" ([S3-1] snippet). It does not state the criteria, the readers or whether labels were assigned at each visit. This is logged as a negative finding, not proof.

The user (not an agent) sends one question to the TCIA contact route; wait 14 days.

| Provenance | Headline order | Fixed sentence |
|---|---|---|
| Assigned at each visit | B2, then B1 | "[z]% (95% CI) of first suspicious visits were labelled pseudoprogression. Of first progression labels, [x]% (95% CI) were followed within 84 days by a non-progression label ([s]% sustained)." |
| Assigned later | B2, then B1 as audit | "[z]% … labelled pseudoprogression by the dataset's readers. In the same labels, [x]% of first progression labels were later contradicted; this measures label consistency, not clinical reversal." |
| **No reply (default)** | **B2 first, then B1 as audit** | "Label timing is undocumented. [z]% (95% CI) of first suspicious visits were labelled pseudoprogression. [x]% of first progression labels were contradicted within 84 days in the dataset's own labels; this is a label-consistency figure." |

The default for no reply is the retrospective reading. B1 is never given first place without documented prospective labelling.

## 9. Interpretation (B2 only; fixed now)

Reference values (literature only, set without the crude exposure count): Radbruch 2015 9/79 = 11.4% [C item 2]; Linhares 2013 10/42 (Macdonald), 2/15 (RANO) [R]; Abbasi 2017 36% (33-40) [R]; RANO 2.0 "up to 30%-40%" [C item 13].

| B2 point estimate | Sentence |
|---|---|
| < 0.10 | "Below Radbruch 2015 (11.4%)." |
| 0.10-0.25 | "Near Radbruch 2015 and Linhares 2013 (24% Macdonald)." |
| 0.25-0.30 | "Between Radbruch 2015 and the pooled 36% (Abbasi 2017)." |
| 0.30-0.40 | "Within the RANO 2.0 and Abbasi 2017 range." |
| > 0.40 | "Above the RANO 2.0 and Abbasi 2017 range." |

Always followed by the CI and "definitions differ (section 11)". If the CI spans two rows: "does not distinguish between [rows]".

**B1 gets no PsP-incidence comparison.** Numerators, denominators and time scales differ. The only fixed B1 comparison is to the disclosed crude figure (section 13): "The estimate is [x]; an earlier crude look at all 180 rows (author-reported) gave about 0.42." This lets a reader see whether the result moved.

## 10. Prior art

### 10.1 Table (additions this loop marked new)

| Work | What it reports | Relevant to | Status |
|---|---|---|---|
| Radbruch 2015 | PsP 9/79 among flagged; by month 6/45, 2/17, 1/9, 0/8 | B2, B1-late | read via [C] |
| Brandes 2008 | psPD 32/50 enlarging first MRI | B2 (different denominator) | read via [C] |
| Linhares 2013 | 10/42, 2/15 | B2 | [R] |
| Abbasi 2017 | pooled 36% (33-40) | B2 | [R] |
| Hoosemans 2025 | 71% of PsP after 4 months | B1-late | read via [C] |
| RANO 2.0 (Wen 2023, PMC10860967) | 30-40% early PsP; confirmation in first 12 weeks | User C | read via [C]; re-seen [S3-2] |
| Ellingson 2017 mRANO | ~50% early changes, ~half PsP | User C | snippet only [S2-2] |
| Youssef (RANO 2.0 ref 9) | confirmed vs unconfirmed PFS | B1 framing | second-hand via RANO 2.0 |
| Abrouk 2018; Young 2011; Taal 2008 | — | — | **not read** |
| **new** Young 2023 review "Pseudoprogression versus true progression in glioblastoma" (escholarship qt1dt1p8kt) | review | context | title/snippet [S3-1] |
| **new** arXiv 2502.03999 | self-supervised PsP vs progression model; Burdenko n = 59 for training | User A; may report label counts | snippet [S3-1] |
| **new** Li 2025, Radiother Oncol (S0167814025046158) | DL model distinguishing PsP using Burdenko | User A; may report label counts | snippet [S3-1] |
| **new** Guo 2025, Cancers 18:36 (PMC12784772) | benchmarks 11 DL models on Burdenko labels at follow-ups 1 and 2 (~3-4 weeks and ~2-3 months post-RT) | User A; uses labels as ground truth | summary read [S3-5] |
| LUMIERE (Suter 2022, s41597-022-01881-7) | expert RANO ratings for consecutive scan pairs, 91 patients | replication | snippet [S2-3], [S3-2] |

**What this changes.** Burdenko labels are already used as ground truth for PsP classification (three papers above). That makes User A real and makes the B1 audit directly useful to them. It also means B2 may already be computable from those papers' class counts. **If any of them reports the first-suspicious-visit PsP share, B2 is a within-cohort replication and is called that.** Their full texts were **not** screened for label counts this loop (could-not-fix 1).

### 10.2 Search log (this loop, Firecrawl web, 2026-12-13)
- [S3-1] "Burdenko glioblastoma progression dataset TCIA pseudoprogression labels study": 8 results; on topic: TCIA collection page, TCIA wiki, arXiv 2502.03999, Li 2025 Radiother Oncol, Guo 2025 Cancers, Young 2023 review.
- [S3-2] "LUMIERE glioblastoma RANO rating progression followed by stable reclassification pseudoprogression longitudinal analysis": 8 results (LUMIERE paper, figshare, arXiv 2509.06511, RANO 2.0, LUMIERE mirrors, a CRO blog, Radiopaedia). **None** reported progression-to-non-progression transitions.
- [S3-5] scrape of PMC12784772 (summary format): no label-reversal analysis in the summary.
- **Not run (could-not-fix 1):** PubMed, Europe PMC and Google Scholar with hit counts; the TCIA/DataCite publication list for DOI 10.7937/E1QP-D183; LUMIERE forward citations; full reads of Ellingson 2017, Abrouk 2018, Youssef, Young 2011, Taal 2008. These remain lock steps with the query strings: `pseudoprogression AND (reversal OR reclassif* OR "subsequent stable")`; `"confirmation scan" AND RANO AND ("competing risk" OR "time-to-event")`; `"late pseudoprogression" AND (12 weeks OR "3 months")`.

### 10.3 Contribution (narrow, final sentence pending full search)
"An outcome-blind, pre-registered audit of how often the open Burdenko progression labels are contradicted by the same dataset's later labels, with a competing-risk estimator and a sustained-reversal rule, plus an open-data PsP share. The closest prior work found is the ML papers that use the same labels as ground truth without reporting their internal consistency (searches incomplete)." **Not a new method.** Under the project's uniqueness rule this track does **not** meet the "new method" bar on its own; it is a data-quality and estimation input to the integration plan. This is stated plainly.

## 11. Comparators (context, not matched)
Unchanged from loop 2 section 11 (Radbruch, Linhares, Brandes, Balaña, Abbasi). B2 shares the denominator type with Radbruch and Linhares. B1 matches none.

## 12. Treatment confound (bounded by design, not by data)
- No treatment field exists [R]. A non-progression label after a call can follow second-line therapy (for example bevacizumab "response").
- **Design bound:** sensitivity event 2 (sustained reversal) and the "before re-confirmation" event bracket the primary. A bevacizumab-driven "response" would usually be sustained, so the sustained rule does **not** remove it; this is stated.
- A published second-line treatment rate for this centre or population was **not found** (could-not-fix 4). So no numeric treatment-confound range is given; B1 is called an **upper bound on PsP-driven reversal** in every write-up.

## 13. Prior exposure (disclosed; note to be hashed)
- Before the v2 plan, the author saw crude counts across all 180 rows: 96 with any progression label, 40 of them with a later non-progression label (40/96 = 0.417, arithmetic). Author-reported; not in an output file.
- **Independence statement:** the B2 bands (section 9) are set only from the cited literature values. The 0.25 planning rate is below the Radbruch-to-Abbasi range and was carried from loop 2; it is used only for an outcome-blind minimum rule.
- **Lock step 1:** write this note to `paper/trackB_exposure_note_2026-12-13.md`, SHA-256 it, and tag it before any further label work.
- Because of this exposure B is **not confirmatory** and every abstract says so.

## 14. Replication
- **LUMIERE** gives ratings for consecutive scan pairs ([S3-2] arXiv 2509.06511 snippet). A pair-level "progressive disease" rating followed by a later non-PD rating can anchor a call, so B1 is computable there, **if** the pair ratings are per follow-up and dated (to be confirmed from the dataset documentation at lock). LUMIERE was used earlier in this project [R], so it is an **exposed** replication and is labelled so.
- **UCSF-PDGM and RHUH-GBM:** not checked for longitudinal labels (could-not-fix 5). Until checked: "no unexposed replication cohort has been identified".

## 15. Lock steps (order is binding)
1. Exposure note hashed and tagged (section 13).
2. Regex, mapping table, unit tests and the label-counting script hashed and tagged **before** any label cell is read.
3. Dates-only checks: done [D]. Censoring simulation from the [D] visit pattern.
4. Label-reading pre-lock counts (first calls overall / ≤ 84 / > 84 days, B2 denominator) only after step 2.
5. Finish searches (section 10.2); screen the three Burdenko ML papers for label counts; update 10.3.
6. Provenance question by the user; 14-day wait.
7. Freeze analysis script; SHA-256 of script and inputs; tag `trackB-prereg-loop3`; push.
8. **External timestamped registration (OSF or AsPredicted) is required.** If the user does not create the account, the title and abstract say "self-registered by git tag; author exposed to crude counts".
9. Run once; deviations log.

## 16. Weakest points (stated next to any result)
1. One centre; label criteria, reader and timing undocumented; default reading is retrospective.
2. Median visit gap 77.5 days ≈ the 84-day window [D]; B1 is close to "next visit".
3. No treatment field; B1 is an upper bound on PsP reversal.
4. MGMT 36% missing [D]; death dates blank for many rows; handled by bounds.
5. Late stratum likely small (94/100 first visits within 84 days [D]).
6. Author exposed to crude counts; not confirmatory.
7. Only an exposed replication cohort.

## 17. Could not fix this loop
1. Full PubMed / Europe PMC / Scholar searches with hit counts, DataCite list, and full reads of Ellingson 2017, Abrouk 2018, Youssef, Young 2011, Taal 2008, and the three Burdenko ML papers: not done in this pass; left as lock step 5.
2. A trial protocol or regulatory document naming late reversal as an open question: not found; User C stays "potential".
3. Label-reading counts (first calls, B2 denominator): deliberately not run, because the freeze in lock step 2 must come first.
4. Numeric treatment-confound range: no source found.
5. UCSF-PDGM and RHUH-GBM label check: not done.
6. Label-construct check (timing of PsP labels against the 12-week window) needs label cells; it is pre-specified as a post-freeze descriptive: share of "pseudo progression" labels dated ≤ 84 days after RT end. If < 50%, clinical wording is limited to "labels in this dataset".
