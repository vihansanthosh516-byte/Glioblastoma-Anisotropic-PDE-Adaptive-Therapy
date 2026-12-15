# Track B lock file — DRAFT (2026-12-13; updated 2026-12-14 for plan loop 5)

**Status: DRAFT. Not a lock.** `src/trackB_audit.py` reads only `paper/trackB_lock_2026-12-13.md` (this draft's name without `_DRAFT`), so this file cannot open the real-data gate. No `Response_*` or `AnonymDeath` cell of `data/external/burdenko_clinical.csv` was read to write the lookup, the script, the tests, the plan or this draft. Only the CSV header row was read, to get the column names.

Plan: `paper/trackB_plan_loop5_2026-12-14.md`. It replaces loop 4 and adds the section-0b pre-lock decisions of 2026-12-14.

## 1. Hash manifest (lock step 2)

**LF** = SHA-256 of the file after converting CRLF to LF. The script checks LF hashes, so git `core.autocrlf=true` (set on this machine) cannot break the gate. This matters in practice: the commit 88b366a checkout turned `tests/test_trackB_audit.py` and `src/trackB_dates_only_prelock.py` into CRLF files in the working tree, so their raw hashes changed while their LF hashes did not. **raw** = SHA-256 of the bytes on disk on 2026-12-14 at about 19:30 local time. Both were computed with Python `hashlib`.

| File | SHA-256 (LF) | SHA-256 (raw, on disk now) |
|---|---|---|
| `src/trackB_label_lookup.json` | `2aa72800436adc77263f7db38731846d9a135bd189a8c93a73e2f9652b6411db` | same |
| `src/trackB_audit.py` | `c29ef9eff83b90395c01795e1bf56e04a27ef7f6750e7657866ae83289f8fc6c` | same |
| `tests/test_trackB_audit.py` | `a6f82754dea5a8453ad8bc89f7350a01640cfce2870040497f12291908798f90` | `d63829633e43d8170a3bd1c92bf5c0d7d454ccd034f7090f278281192640e927` |
| `paper/trackB_plan_loop5_2026-12-14.md` | `16992e00a4dc8be4af86cfc9ce60fb55c296f10d2b24d74e1914c3770501a14e` | same |
| `paper/trackB_plan_loop4_2026-12-13.md` (superseded) | `7407168ff966cd564fdc9e3d02d6094742bfb3874ad746d8c2e928ec22afac6a` | `9cc063de5f041d562fecbd59ea7c7a4ad14a9207f7e1e77436b4ae1724c61abe` |
| [D] `output/trackB_dates_only_prelock_2026-12-13.json` | `8a46da38752f8fc5bed035e251ce7b4b1cee3da41740954d251dcd10b6a13acb` | `0b9ab94078a78734fe9dc0b585f8c695fad9bd020d98fccb9c549c58fa70f838` |
| `src/trackB_dates_only_prelock.py` | `52c89afc8ffc6307c76fbfe0f523058ccc34543656cb85c7c834dfa15cc6f77f` | `98989a5baddc35cd0dbd0b01e4a9d8a48f1f1d2ed5d89f6ef46b79a660872805` (CRLF since 18:36; was `52c89afc…` LF) |
| [P] `output/trackB_precision_projection_2026-12-13.json` | `1b761c75e3e9b82b5f829b93545784df445bbd3661feb69a41db1b34eb0e477b` | `2785feaee3f06d77ddf7ba2cf005450c87988d4d8a7448818e7f34779ac561ab` |
| `src/trackB_precision_projection.py` | `d52d166039e925d8a4309bc7fb2ff45ced47655cad1f216aded8ed2ce95e99bf` | same |
| [F2] `output/integration_feasibility_v2_2026-12-12.json` | `cf72b8fc89205c67ae81339c7401836bf7c413dc8629776b84850a2f009d82d0` | `146557a5b09467a63d828810e078b405e55000fc9e5542048701adb8d2408690` |
| `src/integration_feasibility_v2.py` | `beda970b90615e46dc160c3cdaa8c4b688e7c9e0139fd473b9d4cde4c27531dd` | `f70e4373c9117f34e90e75f49992b7611d20003571b1988f28ab21ad38e890db` |

The plan's evidence keys quote raw-hash prefixes. Those prefixes match the raw hashes of [D], [P] and [F2]. For `trackB_dates_only_prelock.py`, `52c89afc…` now matches only the LF hash, because the file on disk became CRLF. The content is unchanged.

The real lock file must contain these four lines exactly, each at the start of a line. The script refuses to run if any of them is missing or does not match:

```
LOOKUP_SHA256: 2aa72800436adc77263f7db38731846d9a135bd189a8c93a73e2f9652b6411db
AUDIT_SCRIPT_SHA256: c29ef9eff83b90395c01795e1bf56e04a27ef7f6750e7657866ae83289f8fc6c
PLAN_SHA256: 16992e00a4dc8be4af86cfc9ce60fb55c296f10d2b24d74e1914c3770501a14e
REGISTRATION_URL: PENDING
```

`REGISTRATION_URL: PENDING` fails the gate on purpose: the script requires `http://` or `https://`. Replace it with the OSF or AsPredicted URL. **Any later edit to the lookup, the script or the loop-5 plan changes these hashes.** After such an edit, re-run the tests and recompute the hashes before the lock.

## 2. Run order the script enforces (plan lock step 7)
1. `python src/trackB_audit.py --denominators-only` writes `output/trackB_audit_denominators_2026-12-13.json`. It contains counts only: the B1, B1-sustained and B2 denominators for all 8 rules, and no numerators. Log these counts.
2. `python src/trackB_audit.py --provenance later_or_no_reply` (or `at_each_visit`, whichever is documented at the freeze tag) writes `output/trackB_audit_result_2026-12-13.json`. The script refuses this step if the step-1 file is missing. It also refuses to overwrite either output, so each step runs once.

## 3. Pre-lock decisions (made 2026-12-14; recorded in plan loop 5, section 0b)
All decisions below were made before any label cell was read and are implemented and tested.
1. **Section 9 is exhaustive.** Rows (a)-(f) are checked in order. A test confirms that every random CI, every boundary CI and every Clopper-Pearson CI with n ≤ 119 hits exactly one row.
2. **The "rare" use-threshold branch is kept.** The plan now states that it is reachable only with 0 events and n ≥ 72.
3. **The primary label rule is first-named.**
4. **The headline range uses 4 rules:** the primary rule plus 3 single-switch rules. The range over the full 8-rule factorial is reported as a secondary line.
5. **The composite has six shares** (X, P, Ps, D, no later labelled visit, death before any later visit).
6. **B1-sustained:** the denominator is first P calls with ≥ 2 later labelled visits. The share over the full B1 denominator is also reported.
7. **AnonymDeath is parsed as `%m/%d/%y`.** Non-blank values that fail to parse are counted and reported.
8. **The exploratory Aalen-Johansen CIF** runs only if the primary B1 n ≥ 60. Its definition is in plan section 6.
9. **The lock file must carry `PLAN_SHA256`**, and the script checks it.

These items were already in loop 4 and are unchanged:
- transition tables are produced twice, labelled-only and all-visits, with a patient-level bootstrap (B = 2000, seed 20261213);
- the visit-process ratio is flagged if it is above 1.5 or below 1/1.5;
- a post-RT visit is one dated strictly after RT end;
- the population check (n = 100, median gap 77.5 days) is recorded, not enforced.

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
Then compute the note's SHA-256 and git-tag it (plan step 1).

### Step 2: review, hash and tag
1. Read plan loop 5, section 0b, and accept it or change it. If you change anything, the code, tests and hashes must be redone first.
2. Commit the loop-5 plan and the changed lookup, script, tests and this draft. Also commit `output/trackB_dates_only_prelock_2026-12-13.json` and `output/trackB_precision_projection_2026-12-13.json`, which are still untracked.
3. Add a git tag.
4. Run `.venv\Scripts\python.exe -W ignore -m pytest tests/test_trackB_audit.py -q`. Expect 81 passed.

### Step 3: TCIA data dictionary
Download the Burdenko-GBM-Progression data descriptor and data dictionary from TCIA (DOI 10.7937/E1QP-D183). Quote any label-definition text into the lock file. This step is not done yet because the download has not been approved.

### Step 4: external registration (HARD GATE)
1. Register on OSF or AsPredicted. Attach or paste plan loop 5 and this hash manifest.
2. Create `paper/trackB_lock_2026-12-13.md` containing the four lines from section 1, with the real URL in place of `PENDING`.

### Step 5: searches
Run and log the search strings in plan section 10.2, screen the three ML papers, and finalise section 10.3.

### Step 6: provenance question to TCIA (draft below; NOT sent)
Send it through the TCIA helpdesk or contact route. The address `help@cancerimagingarchive.net` comes from memory, so check the current address on the collection page first. The freeze is day 14 or the reply, whichever comes first. A reply after the freeze goes only into the deviations log.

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
- `tests/test_trackB_audit.py`: **81 passed** with `.venv\Scripts\python.exe -W ignore -m pytest tests/test_trackB_audit.py -q`. pytest 9.2.0 was installed into `.venv` on 2026-12-14 because it was missing.
- The Newcombe method-10 values were checked against 7 examples from Newcombe 1998 Table II. The expected values came from memory and were confirmed by the independent implementation to 4 decimals. The source table was not re-opened.
- Clopper-Pearson was checked against the closed forms for 0/n and n/n, and against 5/10 and 1/10. The n ≥ 72 boundary of the "rare" branch is tested.
- Real-mode refusal was checked on the real repository: exit code 2 with "lock file missing", and no output file was written.
