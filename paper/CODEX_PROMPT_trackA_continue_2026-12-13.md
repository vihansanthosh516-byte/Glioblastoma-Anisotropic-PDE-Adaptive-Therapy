# Codex prompt: keep working on Track A (2026-12-13)

Paste everything below the line into Codex.

---

You own **Track A** of the GBM project at `C:\Users\vihan\20206 science fair`. Work in your worktree `C:/Users/vihan/.codex/worktrees/a23/science`. Claude owns Tracks B and C and the integration. Do not edit their files.

## Where Track A stands

Read `paper/trackA_HANDOFF_2026-12-13.md` first. Summary:
- RNA triage **passed** on CPTAC. Sensitivity 29/30, specificity 24/32. 40% of DNA tests are deferred.
- It **failed** to beat existing comparators. Calibration is weak (slope 0.41).
- The CPTAC confirmatory set is **spent**. Never retune on it.

## Your goal now

Turn the honest positive result into a **distinctive, useful contribution**. Do not tweak the spent test.

## Options

Pick the best one after a logged prior-art check.

1. **Fix calibration on development data only.** Use isotonic or Platt recalibration, fit by nested cross-validation on discovery data. Then lock it and test it on a **new** untouched cohort.
2. **Find a new untouched validation cohort** with same-specimen RNA + DNA copy number for primary IDH-wildtype GBM. **TCGA is not allowed** (it is reserved for Track C). Search GEO, EGA, CGGA WES+RNA overlap, GLASS, and Synapse. Report the n and the access status.
3. **Find what the method adds that comparators lack.** Examples: robustness to low purity, single-specimen scoring with no reference panel, mixed-call (subclonal) detection. Prove it on discovery data. Then pre-register it and test it once on a new cohort.
4. **Strengthen the clinical hook.** Find more real settings where RNA exists but DNA does not, with sources, building on `paper/trackA_clinical_hook_2026-12-13.md`.

## Hard rules

**Data and evidence**
- Never fabricate. Never hand-edit output JSONs. Every number must cite a file in `output/`.
- No retuning on spent data (CPTAC PDC000446).
- **Do not touch TCGA-GBM.** Claude will only run your frozen scorer `src/trackA_cdkn2a_score.py` at commit 3eb67a2 on TCGA as a transport check. Do not change that commit.

**Process**
- Run a full prior-art search before claiming novelty. Log every query and its hit count.
- Use the 7 gates before any new test: a real problem, prior art, the truth label, n and power, baselines first, the split, and a pushed lock.
- Use `.venv/Scripts/python.exe -W ignore`. Derive paths from `__file__`.

**Files and git**
- Only edit `src/trackA_*`, `paper/trackA_*` and `output/trackA_*`.
- Before you commit, run `git status --short` and add only your own files.
- Use the commit format `Track A: <what>`. Run `git pull --rebase`, then push.

**Shared memory** (`C:/Users/vihan/memory/`)
- Append to `decisions.md` or `lessons.md`, tagged `[Track A]`.
- In `NOW.md`, replace only your own `- Track A:` line.

**Outside contact**
- Ask the user before any email or other outside contact.

## Report

When a step is done, report:
- what you did;
- whether it worked, with numbers and the file each comes from;
- the weakest point;
- the next step.

Keep going after a failed idea. Log it, then pick the next option. Never stop at a negative result.
