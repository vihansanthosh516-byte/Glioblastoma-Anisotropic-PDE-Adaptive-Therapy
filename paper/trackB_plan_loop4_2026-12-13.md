# Track B plan, loop 4 (2026-12-13): a label-quality audit of a public glioblastoma progression benchmark (Burdenko-GBM-Progression)

**Status:** draft for scored review. Not locked. No per-patient response, progression, pseudoprogression or death value was opened to write this plan. Replaces `trackB_plan_loop3_2026-12-13.md` (kept unchanged).

**What this work is, in one sentence (abstract-level framing, fixed):** *a pre-registered label-quality audit of a public benchmark that machine-learning papers use as ground truth for progression versus pseudoprogression; it is not a clinical estimate of pseudoprogression or reversal rates.*

**Evidence keys**
- **[D]** `output/trackB_dates_only_prelock_2026-12-13.json` (SHA-256 `0b9ab940…f838`), written by `src/trackB_dates_only_prelock.py` (SHA-256 `52c89afc…6f77f`); dates and covariates only.
- **[P]** `output/trackB_precision_projection_2026-12-13.json` (SHA-256 `2785feae…61ab`); arithmetic only.
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json` (SHA-256 `146557a5…8690`).
- **[C]** `paper/integration_citation_check_2026-12-13.md`. **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl` (unverified items stay unverified).
- **[S3]** loop-3 Firecrawl searches (loop-3 plan 10.2). **[S4]** searches run for this loop (section 10.2).
- Hashes above were computed this loop with `sha256sum` (full values in section 15 manifest step).

## 0. What changed from loop 3 (reviewer and red-team items)
1. **Reframed as a label-quality audit** of a public benchmark (Clinical relevance fix 5). User C (trial statisticians) is **dropped from all claims**; no clinical sentence is written in any outcome.
2. **B1 redefined** as "label at the next labelled visit after the first progression label" (a transition estimand), because the median visit gap (77.5 days [D]) is near the 84-day window. The 84-day cumulative incidence (CIF) is dropped as a headline (Statistical fixes 1-2).
3. **Planning rate 0.25 replaced** by the literature value 0.114 (Radbruch 9/79 [C item 2]). Under the loop-3 minimum rule this gives expected events 64 × 0.114 = 7.3 < 15, so **no CIF, no IPCW and no interval-censored estimator** are run. This removes the unverified-package and unstable-IPCW problems instead of patching them.
4. **Section 13 error corrected:** 0.25 lies **inside** the Radbruch (11.4%) to Abbasi (36%) range, not below it.
5. **Use threshold for User A** pre-specified (section 2).
6. **B2 comparison pre-specified** with the decision it changes (the integration plan's PsP prior; section 9).
7. **Full S/P/Ps/X mapping table** written into this plan (section 4).
8. **Patient-level bootstrap, Newcombe CIs, headline-range rule** fixed (section 6).
9. **External registration is a hard gate** before any label cell is read (section 15). Provenance replies after the freeze are deviations only.
10. **MGMT** removed from all inferential analyses; reported complete-case only with the missing share.
11. **Fallback deliverable** (label-transition figure + composite table) pre-written for the likely outcome.
12. **[R] comparator numbers** (Linhares, Abbasi) moved out of the fixed sentences until verified from the primary source.

## 1. Questions (all descriptive estimates with intervals; no hypothesis test)

> In the open Burdenko-GBM-Progression clinical table, IDH-negative patients with a post-RT visit (n = 100 [D]):
> **B1 (primary, audit).** Among patients with a first visit labelled "progression" (P) after RT, what share have a non-progression label (X) at the **next labelled visit**? Reported with the full next-label distribution.
> **B2 (co-primary).** Among first suspicious post-RT visits (S), what share carry a "pseudo progression" label (Ps)?
> **B-transition (descriptive).** The full visit-to-visit label transition table (all patients, all consecutive visit pairs).

## 2. Users and use thresholds

**User A (primary): ML researchers who use Burdenko labels as ground truth.** Papers found so far (search snippet or summary level; **full texts not read**, could-not-fix 1):
- arXiv 2502.03999 (self-supervised PsP vs progression; Burdenko n = 59 used for training) [S3-1]; the reviewer reports it is now published as PMC12085623 (not opened this loop).
- Li 2025, Radiother Oncol, S0167814025046158 [S3-1].
- Guo 2025, Cancers 18:36, PMC12784772: benchmarks 11 DL models on Burdenko labels at follow-ups 1 and 2 [S3-5, summary read].

DOIs for the first two were not resolved this loop (could-not-fix 1). Their reported AUCs were not extracted, so **no paper-specific sensitivity example is given**. Instead a general, pre-specified rule is used:

**Use threshold (fixed now).** If a fraction r of "progression" labels are wrong and the model is otherwise perfect, its measured accuracy on the progression class is capped at 1 − r (arithmetic). So:
- B1 upper 95% bound < 0.05 → "label contradiction is too rare to bias reported metrics by more than about 5 points";
- B1 point estimate ≥ 0.10 → "material for benchmark users: reported metrics on this label set may be biased by up to [B1] on the progression class";
- otherwise → "not distinguishable from either".
The 0.05 and 0.10 cut-points are a judgement (stated as such), chosen before any label cell is read.

**User B: modellers needing a PsP prior** — specifically the integration plan (loop 4), which uses B2 as a candidate transport row. Section 9 states what B2 would change there.

**User C (dropped).** No trial protocol, FDA/EMA document or RANO statement naming late reversal as unresolved was found ([S3], [S4]). Hoosemans 2025 (71% of PsP after 4 months [C]) remains motivation in the discussion only, read via [C], not in full.

**Not claimed:** any change to care; any per-patient statement; any rate for other centres; any clinical reversal rate.

## 3. Data (verified)
- Burdenko-GBM-Progression clinical CSV, TCIA, CC BY 4.0, DOI 10.7937/E1QP-D183 [R]; 180 patients, 2014-2020 (TCIA wiki snippet [S3-1]).
- **Population rule** (quoted from `src/integration_feasibility_v2.py` lines 139-143 in loop 3): IDH "negative", end-of-RT date present, at least one follow-up date after RT end. **n = 100 [D]**.
- **Visits [D]:** post-RT visits median 3 (range 1-10); 17 patients have one post-RT visit; gap quartiles 56.25 / 77.5 / 98.5 days (226 gaps); first post-RT visit median 20.5 days after RT end; 94/100 have it within 84 days.
- **MGMT [D]:** negative 42, positive 22, "?" 1, blank 35 (36% missing/unusable). Used only in a complete-case descriptive table.
- **Outcome-blind B1 denominator bound [D]:** at most 83 patients (100 − 17 single-visit patients) can have a "next labelled visit" after any visit; the B1 denominator is ≤ 83 (arithmetic, upper bound).
- **Label provenance:** undocumented in public pages read so far ([S3-1] wiki snippet). The data descriptor and data dictionary were **not** downloaded this loop (could-not-fix 2).

## 4. Label mapping (frozen by hash before any label cell is read)

Lower-case, collapse whitespace. Regexes: `PROG = (?<!pseudo )\bprogression\b`; `DIST = \bdistant progression\b`; `PSP = \bpseudo progression\b`; `NONPROG = \b(stable|response)\b`.

| Flag | Meaning | Rule |
|---|---|---|
| P | progression call | PROG matches and DIST does not, and PSP does not |
| Ps | pseudoprogression label | PSP matches |
| S | suspicious visit | P or Ps |
| X | non-progression | NONPROG matches and neither PROG nor PSP matches |
| D | distant progression | DIST matches (treated as P in a sensitivity) |
| U | other / blank | none of the above |

The 9 observed vocabulary values [R] are each assigned to one row of this table by a frozen lookup file whose hash is tagged in lock step 2; any value not in the lookup is U. Unit tests: one per vocabulary value, the regex tests, and sequence tests (`P,X` → B1 event; `P,P,X` → no event (next label is P); `P,U,X` → next **labelled** visit is X, event; `P` only → not in denominator).

**Sensitivity rules (all in one table):** any-match rule instead of first-named; D counted as P; U visits skipped vs counted as non-event.

## 5. Estimands

**B1.** Denominator: patients whose first post-RT P visit is followed by at least one labelled (non-U) visit. Numerator: next labelled visit is X. Clopper-Pearson 95% CI. Reported with: share P, Ps, X at the next visit; median days to that visit; share with no later labelled visit (excluded from the denominator, reported as a count).
**B1-sustained (sensitivity):** next two labelled visits both X.
**B1 by timing (descriptive only):** first P ≤ 84 days vs > 84 days after RT end; counts with exact CIs; difference with Newcombe hybrid-score CI only if each stratum ≥ 20; otherwise counts only.
**B2.** Denominator: patients with any S visit after RT; numerator: first S visit is Ps. Clopper-Pearson.
**Composite (descriptive):** of all first P calls: next labelled X / P / Ps / no later labelled visit / recorded death before any later visit — five shares of all first calls, exact CIs.
**Visit-process check (descriptive, label at the call only):** median gap from the first P visit to the next visit, compared with the population median gap (77.5 days [D]). If it differs by > 1.5×, the write-up says "scan timing after a progression label differs from routine timing; B1 reflects the next scan actually done".

## 6. Statistics
- Exact (Clopper-Pearson) CIs for single proportions; Newcombe hybrid-score CI for differences.
- Any statistic using more than one visit per patient (transition table): **patient-level** bootstrap, B = 2000, seed 20261213, percentile CI.
- **Headline uncertainty rule:** the abstract gives the primary estimate with its CI **and** the range [min, max] of point estimates across all pre-specified sensitivity rules (section 4) as one line: "across all pre-specified label rules, [min]-[max]". No single sensitivity is chosen as dominant.
- No CIF, IPCW or interval-censored estimator (section 0 item 3). If, contrary to the planning count, observed first P calls with a later labelled visit reach ≥ 60, an Aalen-Johansen CIF at 84 days is added as **exploratory** only.

## 7. Outcome-blind precision (from [P] and [D])
B2 and B1 exact half-widths at rate 0.3: 0.212 (n 20), 0.173 (n 30), 0.150 (n 40), 0.118 (n 64) [P]. B1 n ≤ 83 [D]. The expected B2 denominator (patients with any S visit) cannot be projected from dates alone, because S is a label; it is counted after the freeze (lock step 4) as a count only, before the numerator is computed. **Rule:** if B2 denominator < 30, B2 is presented pooled with no other cohort (LUMIERE uses RANO pair ratings, not a PsP label, so it cannot be pooled for B2); it is then reported as "very imprecise, counts only".

## 8. Provenance and headline (fixed at freeze)
The user sends one question to the TCIA contact route before the freeze; 14-day wait. **The headline table is fixed by whatever provenance information exists at the freeze tag. A later reply is reported only in the deviations log.**

| Provenance at freeze | Fixed sentence |
|---|---|
| Assigned at each visit | "In this public benchmark, [x]% (95% CI) of first progression labels were followed by a non-progression label at the next labelled visit; [z]% of first suspicious visits were labelled pseudoprogression." |
| Assigned later / no reply (default) | same, plus: "Label timing is undocumented; these are label-consistency figures, not clinical rates." |

## 9. B2 comparison and the decision it changes (fixed now)
Primary comparator: **Radbruch 2015, 9/79 = 11.4%** (same denominator type, [C item 2]). Secondary: RANO 2.0 "up to 30%-40%" [C item 13]. Abbasi 2017 (36%) and Linhares 2013 are [R] only; they are named in the discussion only after a primary-source check.

| B2 95% CI | Sentence | Integration decision |
|---|---|---|
| contains 0.114, excludes 0.30 | "Consistent with Radbruch 2015; below RANO 2.0's upper range." | B2 joins the transport rows; τ re-estimated |
| contains 0.30, excludes 0.114 | "Above Radbruch 2015; within RANO 2.0's range." | B2 joins; the integration's high-p_FP scenario is retained as plausible |
| contains both | "Does not distinguish between published values." | B2 joins with its CI; no scenario change |
| excludes both, below | "Below published values." | B2 joins; flagged as possibly definitional |
| excludes both, above 0.40 | "Above published values." | B2 reported but **not** used as a transport row (definition doubt) |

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
| Label-noise auditing: Northcutt et al. 2021 (label errors in ML test sets); Karimi et al. 2020 (noisy labels in medical image analysis) | general label-error audits | B1 uses **within-patient longitudinal** contradiction rather than model-based error detection | **cited from memory, not re-verified this loop** |
| LUMIERE (Suter 2022) | RANO pair ratings, 91 patients | possible exposed replication of B1 only | snippet |

### 10.2 Search log
- [S3-1], [S3-2], [S3-5]: see loop 3.
- [S4] PubMed E-utilities hit-count queries were attempted this loop and **blocked by the session's permission system**; no counts exist. Logged strings for lock step 5: `pseudoprogression AND (reversal OR reclassif* OR "subsequent stable")`; `"late pseudoprogression"`; `Burdenko AND glioblastoma AND progression`; `"label noise" AND "medical imaging"`; DataCite citations of 10.7937/E1QP-D183.

### 10.3 Contribution (conditional; final after lock step 5)
"A pre-registered audit of internal label consistency in an open GBM progression benchmark used as ML ground truth, plus an open-data PsP share." **Not a new method**; under the project's uniqueness rule this track does not meet the new-method bar. **Unverified:** whether the three ML papers report class counts or consistency checks; full PubMed/Europe PMC search; DataCite citing list; conference abstracts.

## 11. Treatment confound
No treatment field [R]. A non-progression label after a call may follow second-line therapy. B1 is therefore described as "label contradiction, whatever its cause", which is exactly what a benchmark user needs; it is not interpreted as pseudoprogression.

## 12. Replication
LUMIERE: dated per-follow-up RANO ratings are **not yet confirmed** from the Suter 2022 descriptor (could-not-fix 3); it is an exposed cohort [R]. UCSF-PDGM and RHUH-GBM: not checked. Statement until checked: "no unexposed replication cohort has been identified".

## 13. Prior exposure (corrected)
- Author-reported (not in any output file): before loop 2 the author saw crude counts over all 180 rows — 96 with any progression label, 40 with a later non-progression label (0.417, arithmetic).
- **Corrected independence statement:** the B2 comparison (section 9) and the use thresholds (section 2) use literature values and stated judgements only. The old 0.25 planning rate lay **inside** the 11.4%-36% literature range and is no longer used; the minimum rule now uses 0.114.
- **Whether PsP-label counts were seen is unknown to this fixer.** The author must state it in `paper/trackB_exposure_note_2026-12-13.md` (lock step 1). If any PsP tally was seen, B2 is labelled exposed as well. Until that note exists, B2 is treated as **possibly exposed**.
- B is not confirmatory; every abstract says so.

## 14. Fallback deliverable (pre-written for the likely outcome)
One figure: a label-state transition (Sankey) diagram of consecutive labelled visits, all 100 patients; one table: the composite five shares (section 5). Caption fixed: "Label transitions in a public benchmark; label timing [documented / undocumented]; not clinical rates."

## 15. Lock steps (binding order)
1. Author writes the exposure note (section 13), SHA-256, git tag.
2. Lookup table, regexes, unit tests and counting script hashed and tagged. Hash manifest includes [D], [P], [F2] and the producing scripts (hashes in Evidence keys).
3. Download the TCIA data dictionary/descriptor; quote any label-definition text into the lock file.
4. **External timestamped registration (OSF or AsPredicted) by the user — hard gate. No label cell is read without the registration URL in the lock file.**
5. Searches in 10.2 run and logged; three ML papers screened; 10.3 finalised.
6. Provenance question sent; freeze at day 14 or reply, whichever is first.
7. Count denominators (B1, B2) as counts only, logged, then run once. Deviations log.

## 16. Weakest points
1. Label provenance undocumented; default reading is label consistency, not clinical reversal.
2. One centre; n ≤ 83 for B1.
3. No treatment field.
4. Author exposed to crude progression counts; B2 possibly exposed.
5. Use thresholds (0.05/0.10) are judgements.
6. No unexposed replication.

## 17. Could not fix
1. Full-text reads (ML papers, Ellingson, Youssef, Abrouk, Young, Taal, Hoosemans), DOIs for two ML papers, and database hit counts: PubMed E-utilities calls were blocked by the session's permission system; only Firecrawl snippets were available.
2. TCIA data dictionary and provenance: requires download and a user-sent question.
3. LUMIERE per-follow-up dating, UCSF-PDGM/RHUH-GBM label check: not done.
4. Exposure note content: only the author knows what was seen.
5. Paper-specific AUC sensitivity examples: AUCs not extracted (full texts unread); replaced by the general accuracy-cap rule.
6. Verification of Linhares and Abbasi numbers: not done; removed from fixed sentences.
