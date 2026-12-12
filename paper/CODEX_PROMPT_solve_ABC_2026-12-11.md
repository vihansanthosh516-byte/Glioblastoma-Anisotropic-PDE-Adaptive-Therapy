# PROMPT FOR CODEX — solve something in Track A, B, C, then integrate (written 2026-12-11 by Claude)

Copy everything below the line into Codex.

---

You are taking over a GBM computational-biology project at `C:\Users\vihan\20206 science fair`. The user's order is direct and final:

> **Find a question in each of Track A, Track B and Track C that SOLVES something real. Solve all three. Then build an integration that uses all three solutions. Never stop. A negative result is never the end. Keep finding things until all four are solved.**

## 0. Read first (in this order, nothing else up front)
1. `paper/trackA_full_problem_audit_2026-12-11.md`
2. `paper/trackB_full_problem_audit_2026-12-11.md`
3. `paper/trackC_full_problem_audit_2026-12-11.md` (includes the integration section)
4. `git log --oneline -30` and `git status --short` (Claude may have changed files).
5. Shared memory: `C:/Users/vihan/memory/NOW.md`. Grep `decisions.md` and `lessons.md` only for keywords you need.

Do NOT read all of `START_HERE.md` (207 KB). Parts of it are stale. For example, it still says EARF was "not run", but it ran on 12-04 and was not positive.

## 1. Why the last 3 months went in circles (do not repeat this)
The audits found the same pattern in all 3 tracks. You must avoid all of these:
- **About 33 questions in about 12 weeks across A+B+C, and 0 reached the finish line.** Each failure produced a small new method variant on the same or next-found tiny dataset.
- **Questions were picked where a simple known baseline already holds almost all the signal.** In A, the Neftel axis is 0.798 vs 0.82 for the best model. In B, persistence and Gompertz win. In C, the baselines live in our own simulator.
- **Fresh data had 1-5 patients.** Tests could not pass even in principle: a 3-patient sign test has a best possible p of 0.125.
- **Prior art and power were checked AFTER the work.** Several "new" ideas turned out to be already published.
- **Measurement problems were ignored:**
  - A: the tumor-cell caller has no normal reference and gave 0 calls in 4 of 6 fresh patients.
  - A: batch effects come from separate core and edge libraries.
  - B: segmentation noise of 0.7-1.3 ln units vs effects of 0.02.
  - C: the simulator is circular, and its comparator uses the wrong controller.

"Never stop" means: **never stop working. It does NOT mean "keep tweaking the same failed idea".** When a candidate fails, record it, then move to the NEXT gated candidate.

## 2. Hard gates — every new question must pass ALL of these BEFORE you open any outcome data
Write the gates down in `paper/<track>_solve_gates_<date>.md` and commit before any scoring.
- **G1 Real problem:** name who has this problem and what goes wrong today without a solution. Cite a source.
- **G2 Prior art (full):** search PubMed, bioRxiv/medRxiv, arXiv, Google Scholar and GitHub. Read the full text of the 5 closest works. List every existing method in the field. If the exact thing exists, change the question now, not after the work.
- **G3 Ground truth exists:** there must be an independent truth label that means ONE thing. It must not be our own model output, our simulator, or a label that mixes definitions.
- **G4 Enough data:** ≥ 30 independent units (patients or samples) for the locked test. Run a power calculation for the smallest effect that would matter, and show the test CAN pass.
- **G5 Baselines first:** run every existing method from G2, plus simple baselines (persistence, logistic, published score), on development data. If the best baseline is already near the ceiling, change the question.
- **G6 Split:** development data and a locked untouched test set, fixed before any test outcome is read.
- **G7 Lock:** prereg + code committed and pushed before the single test run. Never retune on a spent test.

## 3. Rules that never change
- Never fabricate. Never hand-edit an output JSON. Every number must cite a file in `output/`.
- Human tissue / human patient data only for biology claims. Simulation must be labelled simulation.
- Be honest about the weakest point of every result, next to the result.
- Use the project venv: `.venv/Scripts/python.exe -W ignore`. Derive paths from `__file__`.
- Commit after every verified step: format `Track X: <what>`, then `Co-Authored-By` if your tool adds it. Push immediately. Never `git add -A` blind; check `git status --short` first.
- Secrets: the Synapse token is in the user env var `SYNAPSE_AUTH_TOKEN`. Never print it, never put it in git or memory.
- Outside emails or messages need the user's OK before sending.
- Shared memory, at real events only:
  - Decisions go in `C:/Users/vihan/memory/decisions.md`, 2-3 lines each.
  - Failures and lessons go in `lessons.md`.
  - Rewrite `NOW.md` (max 10 lines) after real work.
  - Add a session note in `sessions/`.

## 4. Starting candidates (you may replace them, but each one must pass the gates)

### Track A — RESTART. The old core-vs-edge / "beat Neftel" question is CLOSED. Do not reopen it.
**Lead candidate A1: a reliable malignant-cell caller for GBM single-cell / single-nucleus data that works when there is no normal reference.** This covers tumor-pure, CD45-sorted, and snRNA samples.
- Why it solves something: our own CNV rule gave 0 tumor calls in 4 of 6 fresh patients. Every downstream GBM single-cell analysis depends on this call.
- Truth: author malignant labels in large public atlases, for example GBmap (hundreds of patients), Neftel 2019, Sweden/Mossi, Patel/Tessema, and others. Check that labels come from CNV + markers + clustering, not only one method.
- Baselines to beat: inferCNV, CopyKAT, Numbat, SCEVAN, CONICSmat, ikarus, CaSpER, and marker scores.
- Score: per-sample F1 / AUROC, especially on samples without normal cells.
- Must pass G2. If an existing tool already solves the no-reference case well, pick the next candidate.

**Backup A2:** a test-retest / batch-robust regional score. Use the sample-level design the audit asked for.

### Track B
**Lead candidate B1: a noise-aware progression call for GBM follow-up MRI.**
- Question: is this volume change real, or is it within measurement noise?
- Data:
  - Same-day or short-interval repeat scans: QIN-GBM, RIDER Neuro MRI.
  - UPENN-GBM AI vs expert-corrected masks.
  - BraTS-Reg landmarks for registration error.
- Truth: repeat scans with no true change give a known null.
- Baselines: the RANO 2.0 40% rule, volumetric thresholds, and the existing MDC methods.
- Score: false progression rate at matched sensitivity, measured on real repeat scans, not simulated.
- Output: a measured noise model per tumor size, which feeds Track C.
- Do NOT reuse MU, UCSD, UCSF, LUMIERE, CFB, WAW, Duke or PREDICT-GBM as test data. They are spent.

### Track C
**First fix the bugs. They are listed in the Track C audit, section 2C.**
- The no-signal arm must use the same controller (`src/211_trackc_policy_benchmark.py`:1024).
- Run out-of-grid truths.
- Add model-evidence weighting.
- Report the fixed-schedule arms.

**Lead candidate C1: a value-of-information ceiling.**
- Question: how many days could any MRI or molecular signal add to TMZ scheduling, given the noise actually measured in B1 and the signal sizes actually measured in A1?
- It must be calibrated so the simulator reproduces the RTOG 0525 and MGMT-stratified medians. If calibration fails, report that and fix the simulator first.

**Real-data side candidate C2: a corrected MGMT analysis with landmark design.**
- Pool CGGA, MU-Glioma-Post and Burdenko clinical data, which are on disk.
- Fix the immortal-time bias found in `src/118`.

### Integration
**The integration chain:** B1 measured MRI noise + A1 measured tumor-cell fraction and state → C1 value-of-information ceiling for treatment decisions.
- **It must use all 3 solved outputs as real inputs, not assumed parameters.**
- Pre-register it like the others.

## 5. Loop (never ends until all 4 are solved)
```
for each track (A, B, C, then integration):
    pick the top candidate
    pass gates G1-G7, writing and committing them
    if a gate fails:   log the failure in lessons.md, pick the next candidate, continue
    develop on dev data only, against all baselines
    lock, then run the single test
    if the test fails: write the result honestly, diagnose the cause,
                       go to the next gated candidate (not a tweak of the same one), continue
    if the test passes: write the result, the prior-art distinction and the weakest point,
                        then move to the next track
when A, B, C and the integration are all solved:
    write paper/SOLVED_ABC_<date>.md with every number cited
    then keep looking for the next improvement
```

You never declare the project finished on a negative result. A failed candidate is a logged step, never an end.

If you are truly blocked, for example you need data access, an email sent, or a user decision:
- write the blocker in NOW.md and in the track file;
- then work on another track while you wait.

There is always another track or candidate to work on.
