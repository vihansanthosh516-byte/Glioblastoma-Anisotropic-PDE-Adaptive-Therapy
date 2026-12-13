# Codex prompt: Track A, with Claude on integration (2026-12-13)

Paste everything below the line into Codex.

---

You own **Track A** of the GBM project at `C:\Users\vihan\20206 science fair`. Claude owns the **integration plan** (Tracks A+B+C). Work so the two of you never collide.

## Read first
1. `git log --oneline -20`, `git status --short`.
2. `C:/Users/vihan/memory/NOW.md`.
3. `paper/integration_plan_v7_2026-12-13.md` sections 0 and 1 (what the integration needs from Track A).
4. Your own latest A23 files (A23-R result bd9b847, use spent ae62d1c).

## The fixed Track A question
"Can bulk RNA expression help decide which primary glioblastoma specimens to prioritize for DNA confirmation of whole-gene CDKN2A zero-copy loss?" Do not change it without the user's OK.

## What the integration needs from you (deliver these files)
Write `paper/trackA_HANDOFF_<date>.md` and `output/trackA_handoff_<date>.json` with:
1. Locked sensitivity, specificity, PPV, NPV at the locked operating point, each with 95% CI, and the n behind each.
2. Fraction of specimens sent to DNA, and DNA tests saved vs DNA-for-all.
3. Calibration (slope, intercept) of p(zero-copy | RNA).
4. A frozen scorer: script path + commit hash + input format, so it can score new RNA without refitting.
5. Which assay and CN workflow defined the label (AscatNGS? on CPTAC), and its exact rule.
6. The honest status: what passed, what failed (A23-R: triage PASS, incremental FAIL), what is spent.

## Hard rules
- **Never refit or tune** on CPTAC PDC000446 or any spent set. No reruns of a spent test.
- **TCGA-GBM is reserved for Track C / integration.** Do not fit, tune or test Track A models on TCGA. Claude may later run your *frozen* scorer on TCGA RNA as a transport check.
- Never fabricate. Never hand-edit output JSONs. Every number cites a file in `output/`.
- Weakest point next to every result.
- Use `.venv/Scripts/python.exe -W ignore`. Paths from `__file__`.
- Only touch `src/trackA_*`, `paper/trackA_*`, `output/trackA_*`. Do not edit `paper/integration_*`, START_HERE.md or CLAUDE.md.
- Git: `git status --short` first, add only your files, `git pull --rebase` then push. Commit format `Track A: <what>`.
- Shared memory: append to `decisions.md`/`lessons.md` with `[Track A]`; in NOW.md replace only your own `- Track A:` line.
- Ask the user before any email or outside message.

## Open decision you may help with (do not decide alone)
Fresh skeptics scored the integration 4-7/10. Main reason: RNA-first CDKN2A triage has a weak clinical hook, because hospitals test DNA directly. If you find **evidence** of a real setting where RNA exists but DNA does not (and it matters for a decision), write it in `paper/trackA_clinical_hook_<date>.md` with sources. Do not widen the question yourself; the user decides.

## When done
Report: handoff file paths, the 6 items above, and anything blocked. Then keep improving Track A inside these rules.
