# Track B plan, loop 1 (2026-12-13): how often is a first "progression" label after chemoradiation later reversed?

**Status:** draft for scored review. Not locked. No outcome analysis has been run. Replaces `trackB_plan_v2_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`
- **[C]** `paper/integration_citation_check_2026-12-13.md` (primary sources opened)
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl` (research notes; items marked UNVERIFIED there stay unverified here)
- **[S1]** searches run in this fix round, logged in section 9.

## 0. What changed from v2, in one paragraph
The 0.20 decision threshold is removed. It had no source, and it was set after a crude reversal count was seen. The study is now **estimation only**: it reports two rates with confidence intervals and a fixed results template, and does not issue a "supports confirmation" verdict. A second estimand (B2) is added, because the labels may be retrospective adjudications rather than calls made at the time. Interval censoring, informative censoring, blank death dates and compound labels now have written rules. Prior art now includes the RANO comparison study behind RANO 2.0 (Youssef et al., cited as ref 9 in Wen 2023) and Radbruch 2015.

## 1. Question and user

> In IDH-negative glioblastoma after chemoradiation, in one open cohort (Burdenko-GBM-Progression), (B1) how often is a first visit labelled "progression" followed within 84 days by a non-progression label, and (B2) what share of first suspicious visits (labelled progression or pseudo progression) carry a pseudo progression label?

**User.** Methods groups who need an empirical, openly reproducible input for how often a first progression label is not final. The direct consumer is this project's integration plan, which needs a measured false-progression input (p_FP) with its uncertainty. A secondary reader is a response-assessment committee; for them the result is **a hypothesis-level data point**, not a basis for a rule change. It needs a second open cohort before anyone acts on it.

**Why this is a live question (verified).** RANO 2.0 requires confirmation of progression within 12 weeks of RT, saying PsP occurs "in up to 30%-40% of patients" in that window [C item 13]. The RANO 2.0 paper states that the supporting study found confirmation scans helpful in the first 3 months after RT but not at other time points ([S1-a], PMC10860967, "Context" section). Radbruch 2015 found PsP among flagged scans beyond 12 weeks (2/17 at 4 months, 1/9 at 7 months) [C item 2], and Hoosemans 2025 reported 71% of PsP after 4 months [C item 1]. So the size of late reversal is still disputed in the literature. This plan adds one open-data estimate. It does not settle it.

## 2. Data (verified facts only)

- **Source:** Burdenko-GBM-Progression clinical CSV, TCIA, CC BY 4.0, DOI 10.7937/E1QP-D183 (Zolotova et al. 2023) [R]. Images are under controlled access and are **not** used.
- **Columns** [R]: `Response_1st_fup` ... `Response_10th_fup` (per-visit label), `Anonym1st_fup` ... `Anonym10th_fup` (per-visit date), `AnonymEnd of RT`, `AnonymDate of surgery`, `IDH1/2`, `MGMT`, `AnonymDeath`, `AgeAtStudyDate`, `Sex`. So a per-visit label **does** exist; B is derivable from the CSV.
- **Label vocabulary** [R]: response; stable; progression; pseudo progression; distant progression; "response, pseudo progression"; "response, distant progression"; "stable, distant progression"; blank (no visit).
- **Rows:** 180 rows, 180 IDs; 178 have a first follow-up date and label [R]. Visits with a date fall from 178 (visit 1) to 5 (visit 10) [R].
- **Primary population:** n = 100, key `burdenko.RT_end_and_IDHneg_and_followup_after_RT` [F2].
- **MGMT:** the TCIA page reports MGMT for 94 of 180 (57 negative, 37 positive); a "?" value counts as missing [R]. The count inside the n = 100 population is **not yet known** and is produced by the pre-lock count script (section 6).
- **Death:** `AnonymDeath` filled for 78 of 180 [R]. Blank is not documented as "alive".
- **Dates:** shifted day-level dates with intervals preserved [R].
- **No field** for re-operation, second-line therapy or any treatment change [R].
- **Label provenance is not documented**: no criteria (RANO, Macdonald) and no reader named [R]. The TCIA page lists no data-descriptor paper [R].

## 3. Estimands (formal)

Time zero for B1 is the date of the first visit labelled progression ("first call"), after RT end.

**Label rules (fixed now, applied by script):**
- *Progression label:* the cell equals "progression" (primary). "Distant progression" alone, or within a compound, counts as progression only in the any-match sensitivity rule.
- *Contradiction:* a later visit whose label contains "stable", "response" or "pseudo progression", and does not contain "progression" as a standalone word.
- *Distant progression followed by progression:* not a contradiction under any rule.
- *Compound cells:* primary rule uses the first-named label; the any-match rule is always reported beside it, whatever the two show. The headline is the primary rule.

**B1 (co-primary).** Cumulative incidence function (CIF) of first contradiction at t = 84 days after the first call. Competing event: death (with a recorded date). Censoring: last labelled visit. Estimator: Aalen-Johansen. 95% CI: log(-log) transform; a bootstrap (B = 2000, seed 20261213) is reported as a check.
- **B1 is an upper bound on PsP-driven reversal.** A reversal can also come from response to a new treatment, which the data cannot see.

**B2 (co-primary).** Among patients whose first non-stable, non-response visit after RT end is labelled progression or pseudo progression ("first suspicious visit"), the proportion labelled pseudo progression at that visit. Exact (Clopper-Pearson) 95% CI.
- Why B2: if the labels were assigned retrospectively by someone who saw later scans, a pseudo progression label would sit on the first suspicious visit itself, and B1 would be near zero by construction. B2 then carries the information. B2 has the same denominator as Radbruch 2015 and Linhares 2013 (PsP among suspected progression), so it is the closer match to published numbers.
- **Pre-lock structural check (no outcomes):** the script reports how often "pseudo progression" first appears at the first suspicious visit versus at a later visit. This shows which estimand carries the signal. Both are reported either way.

**Strata (exploratory).** First call ≤ 84 days vs > 84 days after RT end. Report the CIF risk difference at 84 days with a bootstrap CI, and Gray's test. Labelled exploratory. Reported only if each stratum has ≥ 15 first calls; otherwise counts only.

**B-naive (descriptive).** Proportion contradicted among first calls with ≥ 84 days of follow-up or a death. Reported with a reconciliation line: number of calls censored before 84 days. It is a conditioned subset, so its gap from B1 mixes selection with method; this is stated in the table note.

## 4. Handling irregular visits, censoring and death

- **Interval censoring.** A contradiction is dated at the visit date where it is first seen (right endpoint; primary). Sensitivity: midpoint between that visit and the previous one. A contradiction first seen after a visit gap that spans day 84 is counted inside the window under the "early" assignment and outside under the "late" assignment; both are reported as bounds.
- **Informative censoring.** Patients who stop being imaged after a call may be sicker or on new treatment. Two analyses: (i) IPCW with censoring weights from pre-call covariates (age, time from RT end to call, MGMT where known); (ii) tipping bounds: all censored-before-84-days calls reverse vs none reverse.
- **Blank death dates (formal bounds).** Bound 1: all blanks alive, censored at last visit. Bound 2: every patient with a blank death date and no labelled visit for > 180 days before the data cut is given a death at last visit + 1 day, as a competing event. The script reports how many patients Bound 2 affects before the lock. B1 is reported under both bounds.
- **Reading rule for bounds:** if the two bounds differ by more than 0.10 on B1, the result is described as "sensitive to missing death data" in the abstract. Nothing else changes.

## 5. Prior exposure (disclosed in full)

- Before v2 was written, a design check counted across all 180 rows (not the n = 100 population): 96 patients had any progression label; 40 of those had any later non-progression label. These counts are **author-reported and not yet in an output file**. Before the lock, a script re-derives them and writes `output/trackB_exposure_2026-12-13.json`; that file, not this text, is the citable source.
- This crude figure (about 42%) does not use the 84-day window, the first-call anchor, competing death or censoring. It was seen before the 84-day window was chosen. The window was taken from RANO 2.0, not from these counts.
- Because of this exposure, the study is **not confirmatory**. No threshold verdict is made. That removes the forking path the old 0.20 rule created.

## 6. Pre-lock counts (no outcome values) and stop rules

A script (path fixed at lock) writes `output/trackB_prelock_counts_2026-12-13.json` with:
1. the exact population inequality used for n = 100, read from the code that made the [F2] key;
2. number of first calls (date of first "progression" label after RT end), by stratum;
3. number of first suspicious visits (B2 denominator);
4. number with MGMT known;
5. number affected by death Bound 2;
6. the structural check in section 3 (same-visit vs later pseudo progression).

Items 2-3 use dates and the presence of a progression-type label at the first suspicious visit, which is the denominator, not the reversal outcome. Item 6 reveals partial outcome structure; it is disclosed as such.

**Stop rules (fixed now):**
- If first calls < 30: B1 is reported as counts with an exact CI only, no CIF.
- If a stratum has < 15 first calls: no stratum comparison.

## 7. Precision (planning, to be replaced by the pre-lock counts)

- With 50 first calls and a true rate of 0.40, the binomial 95% CI half-width is about ±0.14 (1.96 × sqrt(0.24/50)). With 30 calls it is about ±0.18. Expected contradiction events at 0.40: about 20 (not 50; v2 confused calls with events).
- So the study can distinguish a rate near 0.10 from one near 0.40, but not 0.30 from 0.40. That is stated as the design limit.

## 8. Comparators (context only, not matched)

| Source | Numerator / denominator | What differs from B |
|---|---|---|
| Radbruch 2015 [C] | 9/79 PsP among patients with ≥25% enhancement increase; by month: 6/45, 2/17, 1/9, 0/8 | Adjudicated PsP; flagged-scan cohort; closest to B2 and to the > 84-day stratum |
| Linhares 2013 [R] | 10/42 (Macdonald), 2/15 (RANO) PsP among early progressors | 6-month stability definition; tiny RANO n |
| Brandes 2008 [C] | 32/50 psPD among enlarging lesions on first MRI | Single centre; first MRI only |
| Balaña 2017 [C] | 56 PsP, 70 early progression (n = 256); 56/126 = 44.4% is our arithmetic, group definitions as reported | Denominator assumes PsP + eP = suspected group |
| Abbasi 2017 meta-analysis [R] | 36% (33-40) | Window not restricted; pooled |

Taal 2008 ("up to 50%") is dropped: no numerator or denominator was extracted. All rows differ from B in definition and in excluding treatment-driven reversal; the table is labelled "context, not matched".

## 9. Prior art and novelty (with search log)

| Work | Unit | Time-to-event | Competing death | Anchored to first call | Open data |
|---|---|---|---|---|---|
| Youssef et al. (RANO 2.0 ref 9; 526 newly diagnosed + 580 recurrent GBM) [S1-a] | trial and clinical cohorts | PFS-OS correlation | no | compares confirmed vs unconfirmed PFS | no |
| Radbruch 2015 [C] | 79 flagged patients | no | no | per-timepoint flag | no |
| Hoosemans 2025 [C] | 175 patients | no | no | no | no |
| Linhares 2013 [R] | 70 patients | KM for OS only | no | no | no |
| Abbasi 2017 [R] | pooled studies | no | no | no | no |
| Abrouk 2018 [S1-b] | statistical note on analysing PsP in trials (Cancer Chemother Pharmacol 81:621) | not read | not read | not read | n/a |
| Ellingson 2017 mRANO | not retrieved this round | UNVERIFIED | | | |

**Search log**
- [R] PubMed, 2026-12-13: pseudoprogression + (cumulative incidence OR competing risk): 5 hits, 1 on topic (Abrouk 2018). "confirmatory scan" + glioblastoma + progression: 0. reclassification/label reversal + pseudoprogression: 2 (titles unresolved).
- [S1-a] Firecrawl web, 2026-12-13, "Youssef 2023 RANO mRANO iRANO confirmation scan glioblastoma pooled trials PFS OS correlation": 5 results; RANO 2.0 full text (PMC10860967) confirms the comparison study and its 3-month finding.
- [S1-b] Firecrawl web, 2026-12-13, Abrouk 2018 title: 5 results; PubMed 29404682 confirms the paper exists. **Abstract and full text not read.**
- Still to run before lock: Europe PMC with the same strings (log counts); forward citations of Wen 2023 and of the Youssef study; read Abrouk 2018 and Ellingson 2017.

**Contribution, stated without "first".** An open-data, call-anchored estimate of label reversal with death as a competing event, plus the matching flagged-visit PsP share (B2), in one public cohort. In the logged searches, no study reported this quantity this way; Youssef et al. used trial and clinical cohorts and measured PFS-OS correlation, not a reversal rate. It is a standard estimator applied to a new open dataset. It is **not** a new method. Late PsP after 12 weeks is already documented (Radbruch, Hoosemans), so the > 84-day stratum adds an estimate, not a discovery.

## 10. Label provenance step

Before the lock, email the dataset authors (Zolotova, Kurmukov) asking: which criteria were used, who assigned labels, and whether labels were assigned at the time or retrospectively. Wait 14 days. Record the reply, or "no reply", in the lock log. **The conclusions are conditional on the answer.** If labels were retrospective, B2 is the main result and B1 is described as a measure of label inconsistency.

## 11. Fixed results template (filled the same way whatever the result)
- Flow diagram: 180 → 100 → first calls → by stratum.
- Table 1: counts by label rule (primary, any-match) and stratum.
- Figure 1: CIF of contradiction with 95% band, death CIF overlaid.
- Table 2: B1 (primary, any-match, IPCW, interval-censoring bounds, death bounds, tipping bounds), B2, B-naive, comparators.
- One sentence: "B1 approximately equal to B-naive" is an expected, reportable outcome when few deaths occur within 84 days; the number of competing deaths is shown.

## 12. Weakest points (stated next to the result in any summary)
1. One centre; undocumented label criteria and timing.
2. No treatment-change field, so B1 is an upper bound on PsP reversal.
3. Blank death dates; handled by bounds, not solved.
4. About 20 expected events; CI half-width about ±0.14.
5. Prior exposure to crude counts (section 5); not confirmatory.
6. Replication: UCSF-PDGM and RHUH-GBM were **not checked** for longitudinal labels. LUMIERE has per-timepoint RANO labels but is spent in this project [R]. No replication cohort is confirmed.

## 13. Lock
1. Script writes `trackB_exposure_2026-12-13.json` and `trackB_prelock_counts_2026-12-13.json`.
2. Freeze the analysis script (label regexes, inequality, seed) and record its SHA-256.
3. Read Abrouk 2018; run and log Europe PMC searches.
4. Send the provenance email; record the reply or 14-day non-reply.
5. Hash inputs; tag `trackB-prereg-loop1`; push. Timestamped external registration (OSF) if the user approves an account.
6. Run once. No retuning. Deviations go in a log.
