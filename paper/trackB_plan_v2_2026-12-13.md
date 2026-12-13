# Track B plan v2 (2026-12-13): stability of first progression calls after chemoradiation

**Status:** draft for scored review. No outcome analysis has been run.

**Evidence:**
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`
- **[C]** `paper/integration_citation_check_2026-12-13.md`
- **[P]** `paper/integration_priorart_log_2026-12-12.md`
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl`: verified facts gathered for this fix round.

## 1. Question and user

> In IDH-negative glioblastoma after chemoradiation, what is the cumulative incidence of a later contradicting label within 12 weeks of the first "progression" call, with death as a competing event? How does it differ for calls ≤12 weeks vs >12 weeks after RT end?

**User and decision.** Trial designers and response-assessment committees decide whether a single unconfirmed progression call can count as an event. RANO 2.0 requires confirmation within 12 weeks of RT (Wen 2023, JCO 41:5187 [R]).

**Pre-stated interpretation.** If B1 for calls ≤12 weeks is ≥0.20, the data support mandatory confirmation in that window. If B1 for calls >12 weeks is also ≥0.20, the data argue that confirmation should extend past 12 weeks. This is the late-pseudoprogression gap: Hoosemans 2025 found 71% of pseudoprogression (PsP) occurred after 4 months [C].

**What B measures.** B measures **label stability**, not ground truth. The dataset has no field for treatment change, re-operation or second-line therapy [R]. So a contradiction can reflect either PsP or a response to a new treatment. Results are reported as "label reversal", never as "PsP rate".

## 2. Data (verified)

- **Source:** Burdenko-GBM-Progression clinical CSV. TCIA, CC BY 4.0, DOI 10.7937/E1QP-D183 (Zolotova et al. 2023) [R].
- **Size:** 180 rows and 180 IDs.
  - 178 have a first follow-up date and label.
  - Follow-up visits per patient decline from 178 (visit 1) to 5 (visit 10) [R].
- **Label assignment is not documented** on TCIA, and no data descriptor exists [R]. This is the main limit.
- **Primary population:** n = 100, from key `burdenko.RT_end_and_IDHneg_and_followup_after_RT` in [F2]. Before the lock, the script that made this key is re-read to confirm its exact inequality.
- **Labels:** response, stable, progression, pseudo progression, distant progression, plus 3 compound labels [R].
  - A "progression call" is any label containing "progression" or "distant progression".
  - A label containing "pseudo progression" counts as a contradiction.
  - Compound labels are counted under both rules: first-named label (primary) and any-match (sensitivity).
- **Death:** `AnonymDeath` is filled for 78 patients [R]. A blank death date is ambiguous. The primary analysis treats blank as "alive, censored at last visit". A sensitivity analysis treats patients with no visit for more than 6 months as possible deaths, which gives bounds.
- **Dates:** shifted day-level dates, with intervals preserved [R].

## 3. Estimands

- **B1 (primary):** Aalen-Johansen cumulative incidence of contradiction within 12 weeks of the first progression call.
  - Contradiction = a later label of stable, response or pseudo progression.
  - Death is a competing event.
  - Patients are censored at their last visit.
  - B1 is reported overall.
- **B1-strata (secondary, descriptive):** calls ≤12 weeks vs >12 weeks after RT end. The minimum detectable difference is computed after the date-only first-call count and is stated. A null result is not read as support for the rule.
- **B-naive:** the simple proportion contradicted among calls with ≥12 weeks of follow-up. This is reported next to B1, to show what the competing-risk framing changes.

## 4. Exposure (disclosed)

- Before this plan, a design check counted totals across all 180 rows:
  - 96 patients had any progression label;
  - 40 of those had a later non-progression label.
- The 12-week window and the strata were chosen afterwards. They match RANO 2.0.
- These counts are re-derived by a script and written to `output/trackB_exposure_2026-12-13.json` before the lock. This file is not written by hand.

## 5. Matched-denominator comparators

All comparators count PsP among patients with suspected early progression:

| Source | PsP among suspected early progression |
|---|---|
| Linhares 2013 [R] | 10/42 (23.8%) by Macdonald; 2/15 (13.3%) by RANO |
| Balaña 2017 [C][R] | 56/(56+70) = 44.4% (our arithmetic) |
| Taal 2008 [R] | up to 50% |
| Abbasi 2017 meta-analysis [R] | 36% (33–40); window not restricted |

Whole-cohort PsP rates (9–29%) are **not** used as comparators. Their denominators differ.

## 6. Precision

- First calls are counted from dates only before the lock. The planning estimate is 50–55 calls, giving an overall 95% CI half-width of about ±0.13.
- The strata are descriptive only.

## 7. Prior art

| Paper | Unit | Time-to-event | Competing death | Anchored to first call |
|---|---|---|---|---|
| Abbasi 2017 [R] | pooled studies | no | no | no |
| Linhares 2013 [R] | 70 patients | KM for OS only | no | no (fixed 6-month rule) |
| Hoosemans 2025 [C] | 175 patients | no | no | no |
| Taal 2008, Brandes 2008 [R] | cohorts | no | no | no |
| STRIDE, Guo 2026 [P] | image pairs | no | no | one label per patient |

- **PubMed searches [R]:**
  - pseudoprogression + (cumulative incidence OR competing risk): 5 hits. Only Abrouk 2018 is on topic, a statistical note.
  - "confirmatory scan" + GBM + progression: 0 hits.
  - reclassification + pseudoprogression: 2 hits.
- **Must read before the lock:** Abrouk 2018. Also re-run the searches with logged counts in Europe PMC, and in Embase if access exists.
- **Contribution, stated honestly:** the first estimate of label reversal of first progression calls that is anchored to the call, uses time-to-event methods and treats death as competing, on an open cohort. It applies a standard estimator. It is not a new method.
- **Not used:** LUMIERE contains this quantity but is spent in this project.

## 8. Weakest points

- One centre.
- Undocumented label criteria.
- No treatment-change field.
- Ambiguous blank death dates.
- About 50 events.

## 9. Lock

1. Script writes the exposure file.
2. Count first calls from dates only.
3. Read Abrouk 2018.
4. Log the searches.
5. Hash the inputs.
6. Tag `trackB-prereg-v2` and push.
7. Run once. No retuning.
