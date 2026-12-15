# Track B lock file — DRAFT (2026-12-13)

**Status: DRAFT. Not a lock.** `src/trackB_audit.py` reads only `paper/trackB_lock_2026-12-13.md` (this draft's name without `_DRAFT`), so this file cannot open the real-data gate. No `Response_*` or `AnonymDeath` cell of `data/external/burdenko_clinical.csv` was read to write the lookup, the script, the tests or this draft. Only the CSV header row was read, to get the column names.

Plan: `paper/trackB_plan_loop4_2026-12-13.md`, sections 4-6, 8, 9 and 15.

## 1. Hash manifest (lock step 2)

`LF` = SHA-256 of the file after converting CRLF to LF. The script checks these values, so git `core.autocrlf=true` (set on this machine) cannot change them. `raw` = SHA-256 of the bytes on disk on 2026-12-14. Computed with Python `hashlib`.

| File | SHA-256 (LF) | SHA-256 (raw) |
|---|---|---|
| `src/trackB_label_lookup.json` | `35650b863a59ff09c4a71f5c7358138abe73bb52b8960afe7d9f1940db91fc1b` | same |
| `src/trackB_audit.py` | `38b2c68928afea8aecd64e156d358a504bb67286dd794a000420e9269b259a44` | same |
| `tests/test_trackB_audit.py` | `6c4db577cefd96f9106f3aaeb6f3fc2cfebde1ab3fc9a77d64c8eac9d6ae33bf` | same |
| `paper/trackB_plan_loop4_2026-12-13.md` | `7407168ff966cd564fdc9e3d02d6094742bfb3874ad746d8c2e928ec22afac6a` | `9cc063de5f041d562fecbd59ea7c7a4ad14a9207f7e1e77436b4ae1724c61abe` |
| [D] `output/trackB_dates_only_prelock_2026-12-13.json` | `8a46da38752f8fc5bed035e251ce7b4b1cee3da41740954d251dcd10b6a13acb` | `0b9ab94078a78734fe9dc0b585f8c695fad9bd020d98fccb9c549c58fa70f838` |
| `src/trackB_dates_only_prelock.py` | `52c89afc8ffc6307c76fbfe0f523058ccc34543656cb85c7c834dfa15cc6f77f` | same |
| [P] `output/trackB_precision_projection_2026-12-13.json` | `1b761c75e3e9b82b5f829b93545784df445bbd3661feb69a41db1b34eb0e477b` | `2785feaee3f06d77ddf7ba2cf005450c87988d4d8a7448818e7f34779ac561ab` |
| `src/trackB_precision_projection.py` | `d52d166039e925d8a4309bc7fb2ff45ced47655cad1f216aded8ed2ce95e99bf` | same |
| [F2] `output/integration_feasibility_v2_2026-12-12.json` | `cf72b8fc89205c67ae81339c7401836bf7c413dc8629776b84850a2f009d82d0` | `146557a5b09467a63d828810e078b405e55000fc9e5542048701adb8d2408690` |
| `src/integration_feasibility_v2.py` | `beda970b90615e46dc160c3cdaa8c4b688e7c9e0139fd473b9d4cde4c27531dd` | `f70e4373c9117f34e90e75f49992b7611d20003571b1988f28ab21ad38e890db` |

The raw hashes of [D], [P], [F2] and `trackB_dates_only_prelock.py` match the prefixes in the plan's evidence keys.

The real lock file must contain these two lines exactly, each at the start of a line. The script refuses to run if either is missing or does not match:

```
LOOKUP_SHA256: 35650b863a59ff09c4a71f5c7358138abe73bb52b8960afe7d9f1940db91fc1b
AUDIT_SCRIPT_SHA256: 38b2c68928afea8aecd64e156d358a504bb67286dd794a000420e9269b259a44
REGISTRATION_URL: PENDING
```

`REGISTRATION_URL: PENDING` fails the gate on purpose, because the script needs `http://` or `https://`. Replace it with the OSF or AsPredicted URL.

**If you change any decision in section 3 below, the script or lookup changes. You must then re-run the tests and recompute both hashes before the lock.**

## 2. Run order the script enforces (lock step 7)

1. `python src/trackB_audit.py --denominators-only` writes `output/trackB_audit_denominators_2026-12-13.json`. It holds counts only (B1, B1-sustained and B2 denominators for all 8 rules), with no numerators. Log these counts.
2. `python src/trackB_audit.py --provenance later_or_no_reply` (or `at_each_visit`, whichever is documented at the freeze tag) writes `output/trackB_audit_result_2026-12-13.json`. The script refuses to run without the step-1 file. It also refuses to overwrite either output: run it once.

## 3. Implementation decisions the user must confirm or change before the lock

The plan was ambiguous or incomplete on these points. Each choice below is coded and tested. None was tuned on data.

1. **Primary label rule is "first-named".** Plan section 4 lists "any-match rule instead of first-named" as a sensitivity rule, which implies first-named is primary. So the primary rule applies the flag table to the first comma-separated part of the label. Any-match applies it to the whole string. Under first-named, `response, pseudo progression` → X, and under any-match → Ps. This choice moves B1 and B2. In the synthetic run the B2 primary rule gave 25/120, while any-match gave 38/126.
2. **Sensitivity grid is the full 2×2×2 factorial**: naming × D handling × U handling, giving 8 rules with the primary included. The headline range is the min-max over all 8. A one-at-a-time grid (4 rules) would give a narrower range.
3. **Plan section 9 table has two gaps.** No row covers (a) a B2 CI lying strictly between 0.114 and 0.30, or (b) a CI wholly above 0.30 whose lower bound is ≤ 0.40. The script outputs `NOT_COVERED_BY_PLAN_TABLE` and fills in no sentence. Case (a) is plausible: the synthetic run landed there (CI 0.140-0.292). **Add rows before the lock.**
4. **Use-threshold "rare" branch (section 2) is almost unreachable.** The Clopper-Pearson upper bound for 0/n falls below 0.05 only when n ≥ 72 (tested), and the B1 denominator is ≤ 83 [D]. In practice "rare" requires zero events and n ≥ 72. Keep it as is (a stated judgement) or change it before the lock.
5. **B1-sustained denominator**: patients whose first P is followed by ≥ 2 visits under the rule. The share over the full B1 denominator is also reported (`over_B1_denominator`).
6. **Composite (section 5) has more than five shares.** Under the primary rule the next labelled visit can be D (distant progression), which is not one of the plan's five categories. It is reported as its own share so the shares add to 1. Under U-as-non-event rules, U is also a share.
7. **Composite "death before later visit"**: death date ≥ the first-P date and before the next visit (or no next visit). Data errors (death before the first P, or a visit after the recorded death) are counted in `data_flags`.
8. **AnonymDeath date format is unknown.** No value was read. The script parses it as `%m/%d/%y`, like the follow-up dates, and counts any non-blank value it cannot parse (`data_quality.death_value_unparseable`). If that count is above 0, the death share of the composite is under-counted. Record this as a deviation.
9. **Transition tables** are given twice under the primary rule: labelled visits only (U skipped, as in the fallback Sankey) and all visits (U as a state). Both use the patient-level bootstrap (B = 2000, seed 20261213, percentile).
10. **Exploratory Aalen-Johansen CIF** (section 6) runs only if the primary B1 denominator is ≥ 60. Definition: time from the first P; event = next labelled visit is X; competing = next labelled visit P/Ps/D, or death; censored at the last post-RT visit. Point estimate only, labelled EXPLORATORY.
11. **Visit-process check** uses the next visit of any label after the first P. The flag fires if the ratio to the population median gap is > 1.5 or < 1/1.5.
12. **Post-RT visit** = follow-up date strictly after the RT end date. This matches the [D] rule. Visits are ordered by date, with column order breaking ties. Labels with no parseable date are dropped and counted.
13. **Population check**: the result file records whether n = 100 and median gap = 77.5 days are reproduced (`checks_against_D`). A mismatch is a deviation to report. It does not stop the run.

## 4. Lock steps that need the USER

### Step 1: exposure note (`paper/trackB_exposure_note_2026-12-13.md`)
Only you know what you saw. The script needs this file to exist and be non-empty. Suggested content:

```
# Track B exposure note (author, 2026-12-__)
1. Before loop 2 I saw crude counts over all 180 rows: 96 with any progression label,
   40 with a later non-progression label. [confirm or correct]
2. Did I ever see any count or share of "pseudo progression" labels (any subset)? [yes/no; if yes, what]
3. Did I see any per-patient label sequence, or any count by visit number? [yes/no; details]
4. Did I see any AnonymDeath value or death count? [yes/no; details]
5. Anything else seen from Response_* or AnonymDeath columns: [...]
Consequence (plan section 13): if item 2 is yes, B2 is reported as exposed.
```
Then SHA-256 the note and git-tag it (plan step 1).

### Step 2: hash and tag
Confirm or change the decisions in section 3. Re-run `.venv\Scripts\python.exe -W ignore -m pytest tests/test_trackB_audit.py -q` and recompute the hashes if anything changed. Commit, then add a git tag.

### Step 3: TCIA data dictionary
Download the Burdenko-GBM-Progression data descriptor and data dictionary from TCIA (DOI 10.7937/E1QP-D183). Quote any label-definition text into the lock file. Not done: it needs a download you have not approved.

### Step 4: external registration (HARD GATE)
Register on OSF or AsPredicted. Attach or paste the plan, this manifest and the section 3 decisions. Then create `paper/trackB_lock_2026-12-13.md` with the three lines from section 1, with the real URL in place of `PENDING`.

### Step 5: searches
Run and log the plan 10.2 search strings. Screen the three ML papers. Finalise 10.3.

### Step 6: provenance question to TCIA (draft below; NOT sent)
Send it through the TCIA helpdesk / contact route (help@cancerimagingarchive.net, or the collection page's contact link; check the current address on the collection page). The freeze is at day 14 or at the reply, whichever comes first. A later reply goes only into the deviations log.

> **Subject:** Burdenko-GBM-Progression (DOI 10.7937/E1QP-D183): how the Response_kth_fup labels were assigned
>
> Hello,
>
> I am using the clinical table of the Burdenko-GBM-Progression collection for a methods study of label quality. I could not find the following details in the public pages and would be grateful for any information:
>
> 1. Were the `Response_1st_fup` … `Response_10th_fup` labels assigned at the time of each follow-up visit (prospectively, from the clinical report of that scan), or later (retrospectively, with knowledge of later scans or the clinical course)?
> 2. Which criteria were used (e.g. RANO, mRANO, institutional practice), and who assigned the labels (radiologist, neuro-oncologist, consensus)?
> 3. What do the combined values mean, for example "response, pseudo progression" and "stable, distant progression"? Do they describe two findings at the same visit, or a label that was revised?
> 4. How should a blank response cell next to a filled follow-up date be read (not assessed, not available, or no change)?
> 5. Is there a data dictionary or descriptor paper that documents these fields beyond the TCIA collection page?
>
> Thank you for maintaining this collection.

### Step 7: run
Run the two commands in section 2, in order, once each. Keep a deviations log.

## 5. Verification done for this draft
- `tests/test_trackB_audit.py`: 75 passed (`.venv\Scripts\python.exe -W ignore -m pytest tests/test_trackB_audit.py -q`). pytest was not installed in `.venv`. It was installed (`pip install pytest`, 9.2.0) so the briefed command would run.
- Newcombe method-10 values were checked against 7 examples from Newcombe 1998 Table II. The expected values were recalled from memory, then confirmed by the independent implementation to 4 decimals. The source table was not re-opened.
- Clopper-Pearson was checked against closed forms (0/n, n/n) and against 5/10 and 1/10.
- Real-mode refusal was checked on the real repository: exit code 2 with "lock file missing", and no output file was written.
