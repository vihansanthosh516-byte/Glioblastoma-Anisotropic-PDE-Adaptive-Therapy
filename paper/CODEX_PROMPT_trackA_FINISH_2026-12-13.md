# Codex prompt: FINISH Track A, with every category at 8/10 or more (2026-12-13)

Paste everything below the line into Codex.

---

You own **Track A** of the GBM project at `C:\Users\vihan\20206 science fair`. Your worktree is `C:/Users/vihan/.codex/worktrees/a23/science`.

Claude owns Tracks B and C and the integration. Claude is running its own fix-and-score loop on those parts. Do not edit Claude's files.

## The user's definition of "fully finished"

Track A is finished **only when every item below is true and backed by a file**:

1. **New method.** It is clearly distinct from published methods. This is checked by a full prior-art search with every query and hit count logged.
2. **Beats or adds.** It beats **all** existing comparators on the same data and the same score, **or** it adds a capability none of them has, proved by a pre-registered test.
3. **Untouched confirmation.** The win is confirmed on data that were untouched before the lock. The test runs once, with no retuning.
4. **Calibration is good.** The probabilities are trustworthy on the confirmation data, not just the decisions. Example target: calibration slope 0.8–1.2 with its CI reported.
5. **Clinical or research use.** A real setting is shown, with sources, where the method changes a decision.
6. **Honest write-up.** Every number cites an `output/` file. The weakest point is stated next to each result.
7. **Score.** Every category scores **≥ 8/10** from independent fresh reviewers. See the loop below.

## Where Track A stands now (from your handoff)

- Triage passed on CPTAC: sensitivity 29/30, specificity 24/32, 40% of DNA tests deferred.
- It **failed** to beat the comparators. A genome-wide comparator caught as many losses with fewer referrals.
- Calibration slope was 0.413, which is weak.
- CPTAC confirmation is **spent**.

So items 1–5 above are **not met yet**.

## The loop (run it until every category is ≥ 8)

1. **Plan.** Write `paper/trackA_finish_plan_vN_<date>.md`.
   - Choose the route that can meet items 1–5.
   - You may redesign the method, but not the fixed question: *"Can bulk RNA expression help decide which primary GBM specimens to prioritize for DNA confirmation of whole-gene CDKN2A zero-copy loss?"*
2. **Fresh review, one reviewer per category.** Start a **new** reviewer with no shared context for each category. Use a separate Codex session, a subagent, or a fresh ChatGPT chat. Give it only the plan file and the evidence files.
   - Categories:
     - Clinical relevance
     - Novelty vs prior art (the reviewer must search the web itself)
     - Data feasibility
     - Statistical validity
     - Bias control and honesty
     - Likelihood of a presentable honest result
   - Scale: 8 = a demanding journal reviewer would accept this aspect with minor revisions.
   - Save each review as `output/trackA_review_vN_<category>.json`, containing the score, the problems and the fixes.
3. **Red team.** Run one more fresh reviewer that attacks everything: math, leakage, circularity, overclaims, and missed prior art. It lists the top 10 problems with fixes.
4. **Fixer.** Fix every problem in a new plan version (N+1). Then go back to step 2.
5. **Gate.** Only when **all six categories are ≥ 8** do you lock the plan:
   - commit and push it;
   - tag `trackA-finish-prereg-vN`.
   Then build, test and run once.
6. **After the run, review the RESULT the same way.** Use fresh per-category reviewers and the red team. If any category is below 8, write up honestly, start a new candidate route, and loop again.

**Stop condition:** all 7 "fully finished" items are met **and** the result review has every category ≥ 8.

**Blocked:** if you need data access or a user decision, write the blocker in `paper/trackA_blockers.md` and tell the user. Then keep working on the next route.

**Never stop at a negative result.** Log it, learn from it, and pick the next route.

## Routes to consider (check prior art first)

- **A. New untouched cohort.** Find same-specimen RNA + DNA copy number for primary IDH-wildtype GBM. Candidates: GEO, EGA, CGGA (check whether its WES and RNA samples overlap), GLASS primaries, Synapse, and published supplements. **Not TCGA**, which is reserved for Track C.
- **B. Recalibration and fusion.** Do this on discovery data only, with nested cross-validation: recalibrate, and combine with the genome-wide comparator so that the combination beats both. Then test once on the new cohort.
- **C. A capability the others lack.** Examples: single-specimen scoring with no reference panel, robustness to low purity, or detection of mixed or subclonal calls. Prove it on discovery data, then pre-register and test.
- **D. Use setting.** Archive and retrospective RNA-only cohorts. Build on `paper/trackA_clinical_hook_2026-12-13.md`.

## Hard rules

- **Never fabricate.** Never hand-edit output JSONs. Every number cites a file.
- **No retuning on spent data.** CPTAC PDC000446 is spent. Each new test set is used once.
- **Do not touch TCGA-GBM.** Do not change the frozen scorer `src/trackA_cdkn2a_score.py` at commit 3eb67a2. Claude uses it as a transport check. Any new scorer gets a new file name.
- **Seven gates before every test:** real problem, prior art, truth label, n and power, baselines first, split, and a pushed lock.
- **Python:** use `.venv/Scripts/python.exe -W ignore`, with paths from `__file__`.
- **Files:** edit only `src/trackA_*`, `paper/trackA_*` and `output/trackA_*`.
- **Git:** run `git status --short` and add only your own files. Use commit format `Track A: <what>`. Run `git pull --rebase`, then push after every verified step.
- **Shared memory** (`C:/Users/vihan/memory/`): append to decisions.md and lessons.md with the tag `[Track A]`. In NOW.md, replace only your own `- Track A:` line.
- **Ask first:** ask the user before any email or other outside contact.

## Report to the user

Report in simple English, short sentences. Each report covers:
- what you did;
- whether it worked (with numbers and the file each comes from);
- the scores per category;
- the weakest point;
- the next step.

Report only when a loop round ends, or when you are blocked.
