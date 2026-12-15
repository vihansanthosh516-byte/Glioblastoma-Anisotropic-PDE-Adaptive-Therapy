# Track B plan, loop 5 (2026-12-14): a label-quality audit of a public glioblastoma progression benchmark (Burdenko-GBM-Progression)

**Status:** pre-lock draft. Not locked. No per-patient response, progression, pseudoprogression or death value was opened to write this plan. Only the CSV header row was read. Replaces `trackB_plan_loop4_2026-12-13.md` (kept unchanged). Loop 5 = loop 4 plus the pre-lock decisions of section 0b, applied to sections 2, 4, 5, 6, 9 and 15. Implemented in `src/trackB_audit.py` and `src/trackB_label_lookup.json`, and tested in `tests/test_trackB_audit.py`.

**What this work is, in one sentence (abstract-level framing, fixed):** *a pre-registered label-quality audit of a public benchmark that machine-learning papers use as ground truth for progression versus pseudoprogression; it is not a clinical estimate of pseudoprogression or reversal rates.*

**Evidence keys**
- **[D]** `output/trackB_dates_only_prelock_2026-12-13.json` (SHA-256 `0b9ab940…f838`), written by `src/trackB_dates_only_prelock.py` (SHA-256 `52c89afc…6f77f`). Dates and covariates only.
- **[P]** `output/trackB_precision_projection_2026-12-13.json` (SHA-256 `2785feae…61ab`). Arithmetic only.
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json` (SHA-256 `146557a5…8690`).
- **[C]** `paper/integration_citation_check_2026-12-13.md`. **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl` (unverified items stay unverified).
- **[S3]** loop-3 Firecrawl searches (loop-3 plan 10.2). **[S4]** loop-4 searches (section 10.2).
- Full hash values: `paper/trackB_lock_DRAFT_2026-12-13.md`, section 1.

## 0. What changed from loop 3 (reviewer and red-team items)
1. **Reframed as a label-quality audit** of a public benchmark (Clinical relevance fix 5). User C (trial statisticians) is **dropped from all claims**. No clinical sentence is written in any outcome.
2. **B1 redefined** as "label at the next labelled visit after the first progression label", a transition estimand. The reason: the median visit gap (77.5 days [D]) is near the 84-day window. The 84-day cumulative incidence (CIF) is dropped as a headline (Statistical fixes 1-2).
3. **Planning rate 0.25 replaced** by the literature value 0.114 (Radbruch 9/79 [C item 2]). Under the loop-3 minimum rule this gives expected events 64 × 0.114 = 7.3 < 15. So no CIF, no IPCW and no interval-censored estimator are run as primary analyses. The only exception is the exploratory trigger in section 6.
4. **Section 13 error corrected:** 0.25 lies **inside** the Radbruch (11.4%) to Abbasi (36%) range, not below it.
5. **Use threshold for User A** pre-specified (section 2).
6. **B2 comparison pre-specified** with the decision it changes (the integration plan's PsP prior; section 9).
7. **Full S/P/Ps/X mapping table** written into this plan (section 4).
8. **Patient-level bootstrap, Newcombe CIs, headline-range rule** fixed (section 6).
9. **External registration is a hard gate** before any label cell is read (section 15). Provenance replies after the freeze are deviations only.
10. **MGMT** removed from all inferential analyses. It is reported complete-case only, with the missing share.
11. **Fallback deliverable** (label-transition figure + composite table) pre-written for the likely outcome.
12. **[R] comparator numbers** (Linhares, Abbasi) moved out of the fixed sentences until verified from the primary source.

## 0b. Pre-lock decisions 2026-12-14
Made before any label cell was read. They resolve ambiguities found while implementing loop 4. No data informed any of them, because the only "results" seen so far came from fake synthetic patients.
1. **Section 9 is exhaustive.** The B2 95% CI is classified by six mutually exclusive rows, (a)-(f), that together cover every possible CI. Loop 4 had no row for a CI strictly between 0.114 and 0.30, or for one wholly above 0.30 with a lower bound ≤ 0.40. A unit test checks that 20,000 random CIs, all boundary values and every Clopper-Pearson CI for n ≤ 119 each hit exactly one row.
2. **The "rare" use-threshold branch is kept, and its reach is stated** (section 2). With exact arithmetic it is reachable only with 0 events and n ≥ 72.
3. **The primary label rule is first-named** (section 4).
4. **The headline range uses the primary rule plus the 3 single-switch rules (4 rules).** The range over the full 2×2×2 factorial (8 rules) is reported as a secondary line (section 6).
5. **The composite has six shares**, including D (section 5).
6. **B1-sustained denominator:** first P calls with ≥ 2 later visits under the rule. The share over the full B1 denominator is also reported (section 5).
7. **AnonymDeath is parsed as `%m/%d/%y`**, the same format as the follow-up dates. Non-blank values that cannot be parsed are counted and reported (section 5).
8. **Exploratory Aalen-Johansen CIF:** its definition is written into section 6. It runs only if the primary B1 n ≥ 60 and is labelled exploratory.
9. **The lock file must carry the hash of this plan** (`PLAN_SHA256`), as well as the lookup and script hashes. The script checks all three (section 15).

## 1. Questions (all descriptive estimates with intervals; no hypothesis test)

> In the open Burdenko-GBM-Progression clinical table, IDH-negative patients with a post-RT visit (n = 100 [D]):
> **B1 (primary, audit).** Among patients with a first visit labelled "progression" (P) after RT, what share have a non-progression label (X) at the **next labelled visit**? Reported with the full next-label distribution.
> **B2 (co-primary).** Among first suspicious post-RT visits (S), what share carry a "pseudo progression" label (Ps)?
> **B-transition (descriptive).** The full visit-to-visit label transition table (all patients, all consecutive visit pairs).

## 2. Users and use thresholds

**User A (primary): ML researchers who use Burdenko labels as ground truth.** Papers found so far were read at search-snippet or summary level only; **full texts were not read** (could-not-fix 1):
- arXiv 2502.03999 (self-supervised PsP vs progression; Burdenko n = 59 used for training) [S3-1]. The reviewer reports it is now published as PMC12085623 (not opened).
- Li 2025, Radiother Oncol, S0167814025046158 [S3-1].
- Guo 2025, Cancers 18:36, PMC12784772: benchmarks 11 DL models on Burdenko labels at follow-ups 1 and 2 [S3-5, summary read].

DOIs for the first two were not resolved (could-not-fix 1). Their reported AUCs were not extracted, so **no paper-specific sensitivity example is given**. Instead a general, pre-specified rule is used:

**Use threshold (fixed now).** Suppose a fraction r of "progression" labels are wrong and the model is otherwise perfect. Then its measured accuracy on the progression class is capped at 1 − r (arithmetic). So:
- B1 upper 95% bound < 0.05 → "label contradiction is too rare to bias reported metrics by more than about 5 points";
- B1 point estimate ≥ 0.10 → "material for benchmark users: reported metrics on this label set may be biased by up to [B1] on the progression class";
- otherwise → "not distinguishable from either".

The 0.05 and 0.10 cut-points are a judgement (stated as such), chosen before any label cell is read.

**Reach of the "rare" branch (decision 0b.2, exact arithmetic).** The Clopper-Pearson upper bound for 0/n is 1 − 0.025^(1/n). It falls below 0.05 only when n ≥ 72 (n = 72: 0.0499; n = 71: 0.0506). With one or more events it stays above 0.05 for every n ≤ 83 (e.g. 1/83). B1's denominator is ≤ 83 [D]. So "rare" is reachable only with **0 events and n ≥ 72**. If B1 is low but not zero, the likely sentence is "not distinguishable from either". The branch is kept as written.

**User B: modellers needing a PsP prior.** Specifically, the integration plan (loop 4) uses B2 as a candidate transport row. Section 9 states what B2 would change there.

**User C (dropped).** No trial protocol, FDA/EMA document or RANO statement naming late reversal as unresolved was found ([S3], [S4]). Hoosemans 2025 (71% of PsP after 4 months [C]) remains motivation in the discussion only. It was read via [C], not in full.

**Not claimed:** any change to care; any per-patient statement; any rate for other centres; any clinical reversal rate.

## 3. Data (verified)
- Burdenko-GBM-Progression clinical CSV, TCIA, CC BY 4.0, DOI 10.7937/E1QP-D183 [R]. 180 patients, 2014-2020 (TCIA wiki snippet [S3-1]).
- **Column layout (header row only):** `Response_kth_fup` labels are paired with `Anonymkth_fup` dates, k = 1..10. Other columns: `AnonymEnd of RT`, `IDH1/2`, `MGMT`, `AnonymDeath`.
- **Population rule** (quoted from `src/integration_feasibility_v2.py` lines 139-143 in loop 3): IDH "negative", end-of-RT date present, at least one follow-up date after RT end. **n = 100 [D]**.
- **Post-RT visit:** a follow-up date strictly after the RT end date (dates parsed `%m/%d/%y`). Visits are ordered by date, with column order breaking ties. A label with no parseable date is dropped and counted.
- **Visits [D]:** post-RT visits median 3 (range 1-10). 17 patients have one post-RT visit. Gap quartiles 56.25 / 77.5 / 98.5 days (226 gaps). The first post-RT visit falls a median 20.5 days after RT end, and 94/100 patients have it within 84 days.
- **MGMT [D]:** negative 42, positive 22, "?" 1, blank 35 (36% missing or unusable). Used only in a complete-case descriptive table.
- **Outcome-blind B1 denominator bound [D]:** at most 83 patients (100 − 17 single-visit patients) can have a "next labelled visit" after any visit. So the B1 denominator is ≤ 83 (arithmetic, upper bound).
- **Population check:** the result file records whether n = 100 and the median gap of 77.5 days are reproduced. A mismatch is a deviation and is reported.
- **Label provenance:** undocumented in the public pages read so far ([S3-1] wiki snippet). The data descriptor and data dictionary have **not** been downloaded yet (lock step 3).

## 4. Label mapping (frozen by hash before any label cell is read)

Lower-case, collapse whitespace, strip. Regexes: `PROG = (?<!pseudo )\bprogression\b`; `DIST = \bdistant progression\b`; `PSP = \bpseudo progression\b`; `NONPROG = \b(stable|response)\b`.

| Flag | Meaning | Rule |
|---|---|---|
| P | progression call | PROG matches and DIST does not, and PSP does not |
| Ps | pseudoprogression label | PSP matches |
| S | suspicious visit | P or Ps |
| X | non-progression | NONPROG matches and neither PROG nor PSP matches |
| D | distant progression | DIST matches (treated as P in a sensitivity) |
| U | other / blank | none of the above |

Each visit gets one category, by the precedence Ps > D > P > X > U.

**Primary rule: first-named (decision 0b.3).** The flag table is applied to the **first comma-separated part** of the normalized label. Under this rule:

| Value | first-named (primary) | any-match | first-named, D as P | any-match, D as P |
|---|---|---|---|---|
| response | X | X | X | X |
| stable | X | X | X | X |
| progression | P | P | P | P |
| pseudo progression | Ps | Ps | Ps | Ps |
| distant progression | D | D | P | P |
| response, pseudo progression | X | Ps | X | Ps |
| response, distant progression | X | D | X | P |
| stable, distant progression | X | D | X | P |
| (blank) | U | U | U | U |

These assignments are held in the frozen lookup `src/trackB_label_lookup.json`. When the script loads the lookup, it checks every entry against the regexes. Any value not in the lookup is U and is counted. Unit tests cover one test per vocabulary value (against a hand-written table), the regexes, and the sequences `P,X` → B1 event; `P,P,X` → no event (next label is P); `P,U,X` → next **labelled** visit is X, so an event; `P` only → not in the denominator.

**Sensitivity switches:** (i) any-match instead of first-named; (ii) D counted as P; (iii) U visits counted as non-events instead of skipped. Under (iii), the "next visit" is the next visit of any label, and a U visit there is a non-event. Every estimate is computed under all 8 combinations, and all of them appear in one sensitivity table. Section 6 says which rules enter the headline range.

## 5. Estimands

**B1.** Denominator: patients whose first post-RT P visit is followed by at least one labelled (non-U) visit. Numerator: the next labelled visit is X. Clopper-Pearson 95% CI. Reported with:
- the share of P, Ps, X and D at the next visit;
- the median number of days to that visit;
- the number of first P calls with no later labelled visit (excluded from the denominator, reported as a count).

**B1-sustained (sensitivity; decision 0b.6).** Numerator: the next two labelled visits are both X. Denominator: first P calls with **≥ 2** later labelled visits. Also reported: the same numerator as a share of the full B1 denominator.

**B1 by timing (descriptive only).** First P ≤ 84 days vs > 84 days after RT end. Counts with exact CIs. The difference gets a Newcombe hybrid-score CI only if each stratum has ≥ 20 patients; otherwise counts only.

**B2.** Denominator: patients with any S visit after RT. Numerator: the first S visit is Ps. Clopper-Pearson CI.

**Composite (descriptive; decision 0b.5): six shares of all first P calls, with exact CIs.** Each first P call falls in exactly one of:
1. next labelled visit X;
2. next labelled visit P;
3. next labelled visit Ps;
4. next labelled visit D;
5. no later labelled visit;
6. recorded death before any later visit.

"Recorded death before any later visit" means a death date on or after the first-P date and before the next labelled visit (or with no next labelled visit). Under the U-as-non-event sensitivity, U is a seventh share. Data errors are counted, not corrected: a death before the first P, and a labelled visit after the recorded death.

**AnonymDeath (decision 0b.7).** Parsed as `%m/%d/%y`. Non-blank values that cannot be parsed are counted (`death_value_unparseable`) and reported. If that count is above 0, the death share is under-counted, and this is logged as a deviation.

**Visit-process check (descriptive, label at the call only).** The median gap from the first P visit to the next visit of any label, compared with the population median gap (77.5 days [D], recomputed in the run). If the ratio is > 1.5 or < 1/1.5, the write-up says: "scan timing after a progression label differs from routine timing; B1 reflects the next scan actually done".

**MGMT.** B1 and B2 counts by MGMT (negative / positive / missing or unusable), complete-case, with the missing share. No inference.

## 6. Statistics
- Exact (Clopper-Pearson) CIs for single proportions. Newcombe hybrid-score (method 10) CIs for differences.
- Any statistic that uses more than one visit per patient (the transition tables) uses a **patient-level** bootstrap: B = 2000, seed 20261213, percentile CI. Two tables are given under the primary rule: labelled visits only (U skipped), and all visits (U as a state).
- **Headline uncertainty rule (decision 0b.4):** the abstract gives the primary estimate with its CI, **and** one line with the range [min, max] of point estimates over the **primary rule plus the 3 single-switch rules** (4 rules): "across all pre-specified label rules, [min]-[max]". A secondary line gives the range over the full 8-rule factorial: "across the full 8-rule factorial of label rules, [min]-[max]". No single sensitivity is chosen as dominant.
- No CIF, IPCW or interval-censored estimator as a primary analysis (section 0, item 3).
- **Exploratory Aalen-Johansen CIF (decision 0b.8).** Computed only if the primary B1 denominator is **≥ 60**. Reported as a point estimate labelled EXPLORATORY.
  - Subjects: all patients with a first post-RT P visit.
  - Time origin: the first P visit.
  - Event of interest: the next labelled visit is X, at the time of that visit.
  - Competing events: the next labelled visit is P, Ps or D (at that visit), or a recorded death before any later labelled visit (at death).
  - Censoring: at the last post-RT visit of any label when neither occurs.
  - Estimand: the cumulative incidence of the event of interest at 84 days. Events are processed before censorings at tied times.

## 7. Outcome-blind precision (from [P] and [D])
B2 and B1 exact half-widths at rate 0.3: 0.212 (n 20), 0.173 (n 30), 0.150 (n 40), 0.118 (n 64) [P]. B1 n ≤ 83 [D].

The expected B2 denominator (patients with any S visit) cannot be projected from dates alone, because S is a label. It is counted after the freeze (lock step 7a) as a count only, before any numerator is computed.

**Rule:** if the B2 denominator is < 30, B2 is presented alone, pooled with no other cohort. LUMIERE uses RANO pair ratings, not a PsP label, so it cannot be pooled for B2. B2 is then reported as "very imprecise, counts only", and the section-9 sentence is not reported.

## 8. Provenance and headline (fixed at freeze)
The user sends one question to the TCIA contact route before the freeze, then waits up to 14 days. **The headline table is fixed by whatever provenance information exists at the freeze tag. A later reply is reported only in the deviations log.**

| Provenance at freeze | Fixed sentence |
|---|---|
| Assigned at each visit | "In this public benchmark, [x]% (95% CI) of first progression labels were followed by a non-progression label at the next labelled visit; [z]% of first suspicious visits were labelled pseudoprogression." |
| Assigned later / no reply (default) | same, plus: "Label timing is undocumented; these are label-consistency figures, not clinical rates." |

## 9. B2 comparison and the decision it changes (fixed now; exhaustive, decision 0b.1)
Primary comparator: **Radbruch 2015, 9/79 = 11.4%** (same denominator type, [C item 2]). Secondary: RANO 2.0 "up to 30%-40%" [C item 13]. Abbasi 2017 (36%) and Linhares 2013 are [R] only. They are named in the discussion only after a primary-source check.

Let the B2 95% CI be [lo, hi]. Rows are checked in order (a)-(f). They are mutually exclusive and together cover every possible CI.

| Row | Condition on [lo, hi] | Sentence | Integration decision |
|---|---|---|---|
| (a) | lo > 0.40 | "Above published values." | B2 reported but **not** used as a transport row (definition doubt) |
| (b) | hi < 0.114 | "Below published values." | B2 joins; flagged as possibly definitional |
| (c) | lo ≤ 0.114 ≤ hi and hi < 0.30 | "Consistent with Radbruch 2015; below RANO 2.0's upper range." | B2 joins the transport rows; τ re-estimated |
| (d) | lo ≤ 0.114 and hi ≥ 0.30 | "Does not distinguish between published values." | B2 joins with its CI; no scenario change |
| (e) | lo > 0.114 and hi < 0.30 | "Above Radbruch 2015 but below RANO 2.0's upper range." | B2 joins the transport rows; τ re-estimated |
| (f) | lo > 0.114 and hi ≥ 0.30 and lo ≤ 0.40 | "Above Radbruch 2015; within RANO 2.0's range." | B2 joins; the integration's high-p_FP scenario is retained as plausible |

If the B2 denominator is < 30 (section 7), the row is computed but not reported. The text says "very imprecise, counts only" instead.

## 10. Prior art

### 10.1 Table
| Work | Relevance | How B1/B2 differ | Status |
|---|---|---|---|
| Radbruch 2015 | PsP 9/79 among flagged | B2 uses the same denominator in an open set | via [C] |
| Brandes 2008 | 32/50 early enlargement | different denominator | via [C] |
| Hoosemans 2025 | 71% of PsP after 4 months | motivation only | via [C] |
| RANO 2.0 (Wen 2023, PMC10860967) | confirmation within 12 weeks | no clinical claim made | via [C] |
| Ellingson 2017 (mRANO); Youssef; Abrouk 2018; Young 2011; Taal 2008 | PsP timing; confirmed vs unconfirmed progression | B1 is a label-consistency audit in a fixed public file, not a confirmation-scan rule | **not read** (could-not-fix 1) |
| arXiv 2502.03999 / PMC12085623; Li 2025; Guo 2025 | use Burdenko labels as ground truth | B1 audits those labels; **if any reports first-suspicious PsP share, B2 is relabelled a replication** | snippet/summary |
| Label-noise auditing: Northcutt et al. 2021 (label errors in ML test sets); Karimi et al. 2020 (noisy labels in medical image analysis) | general label-error audits | B1 uses **within-patient longitudinal** contradiction rather than model-based error detection | **cited from memory, not re-verified** |
| LUMIERE (Suter 2022) | RANO pair ratings, 91 patients | possible exposed replication of B1 only | snippet |

### 10.2 Search log
- [S3-1], [S3-2], [S3-5]: see loop 3.
- [S4] PubMed E-utilities hit-count queries were attempted in loop 4 and **blocked by the session's permission system**, so no counts exist. Logged strings for lock step 5:
  - `pseudoprogression AND (reversal OR reclassif* OR "subsequent stable")`
  - `"late pseudoprogression"`
  - `Burdenko AND glioblastoma AND progression`
  - `"label noise" AND "medical imaging"`
  - DataCite citations of 10.7937/E1QP-D183

### 10.3 Contribution (conditional; final after lock step 5)
"A pre-registered audit of internal label consistency in an open GBM progression benchmark used as ML ground truth, plus an open-data PsP share." **This is not a new method**: under the project's uniqueness rule, this track does not meet the new-method bar.

**Unverified:**
- whether the three ML papers report class counts or consistency checks;
- the full PubMed/Europe PMC search;
- the DataCite citing list;
- conference abstracts.

## 11. Treatment confound
There is no treatment field [R]. A non-progression label after a call may follow second-line therapy. B1 is therefore described as "label contradiction, whatever its cause", which is exactly what a benchmark user needs. It is not interpreted as pseudoprogression.

## 12. Replication
- LUMIERE: dated per-follow-up RANO ratings are **not yet confirmed** from the Suter 2022 descriptor (could-not-fix 3). It is an exposed cohort [R].
- UCSF-PDGM and RHUH-GBM: not checked.

Statement until these are checked: "no unexposed replication cohort has been identified".

## 13. Prior exposure (corrected)
- Author-reported (not in any output file): before loop 2 the author saw crude counts over all 180 rows. 96 had any progression label, and 40 had a later non-progression label (0.417, arithmetic).
- **Corrected independence statement:** the B2 comparison (section 9) and the use thresholds (section 2) use literature values and stated judgements only. The old 0.25 planning rate lay **inside** the 11.4%-36% literature range and is no longer used. The minimum rule now uses 0.114. The section-0b decisions were made without any label data; the only numbers seen came from synthetic patients.
- **Whether PsP-label counts were seen is unknown to this fixer.** The author must state it in `paper/trackB_exposure_note_2026-12-13.md` (lock step 1). If any PsP tally was seen, B2 is labelled exposed as well. Until that note exists, B2 is treated as **possibly exposed**.
- B is not confirmatory; every abstract says so.

## 14. Fallback deliverable (pre-written for the likely outcome)
- One figure: a label-state transition (Sankey) diagram of consecutive labelled visits, all 100 patients.
- One table: the six composite shares (section 5).
- Fixed caption: "Label transitions in a public benchmark; label timing [documented / undocumented]; not clinical rates."

## 15. Lock steps (binding order)
1. The author writes the exposure note (section 13), computes its SHA-256 and git-tags it.
2. The lookup table, regexes, unit tests, counting script and **this plan** are hashed and tagged. The hash manifest also includes [D], [P], [F2] and the scripts that produced them (`paper/trackB_lock_DRAFT_2026-12-13.md`, section 1). The lock file `paper/trackB_lock_2026-12-13.md` must contain `LOOKUP_SHA256`, `AUDIT_SCRIPT_SHA256` and `PLAN_SHA256` lines. The script checks all three (LF-normalised SHA-256) and refuses to run on any mismatch.
3. Download the TCIA data dictionary/descriptor and quote any label-definition text into the lock file.
4. **External timestamped registration (OSF or AsPredicted) by the user — hard gate. No label cell is read without the registration URL in the lock file** (`REGISTRATION_URL: http...`, checked by the script).
5. Run and log the searches in 10.2. Screen the three ML papers and finalise 10.3.
6. Send the provenance question. Freeze at day 14 or at the reply, whichever comes first.
7. a. `python src/trackB_audit.py --denominators-only`: B1, B1-sustained and B2 denominators, counts only. Logged.
   b. `python src/trackB_audit.py --provenance <at freeze>`: run once. The script refuses to run without 7a, and refuses to overwrite either output. Keep a deviations log.

## 16. Weakest points
1. Label provenance is undocumented, so the default reading is label consistency, not clinical reversal.
2. One centre; n ≤ 83 for B1.
3. No treatment field.
4. The author was exposed to crude progression counts, and B2 is possibly exposed.
5. The use thresholds (0.05/0.10) are judgements. The "rare" branch needs 0 events and n ≥ 72.
6. There is no unexposed replication.
7. The AnonymDeath format has not been checked (decision 0b.7). Unparseable values are counted, not repaired.

## 17. Could not fix
1. Full-text reads (ML papers, Ellingson, Youssef, Abrouk, Young, Taal, Hoosemans), DOIs for two ML papers, and database hit counts. PubMed E-utilities calls were blocked by the session's permission system, and only Firecrawl snippets were available.
2. TCIA data dictionary and provenance: these need a download and a question sent by the user.
3. LUMIERE per-follow-up dating, and the UCSF-PDGM/RHUH-GBM label check: not done.
4. Exposure note content: only the author knows what was seen.
5. Paper-specific AUC sensitivity examples: AUCs were not extracted (full texts unread), so the general accuracy-cap rule replaces them.
6. Verification of the Linhares and Abbasi numbers: not done; they were removed from the fixed sentences.
