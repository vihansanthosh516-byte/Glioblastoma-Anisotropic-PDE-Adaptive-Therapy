# Track A tumor-cell position, v2 ideas (2026-12-11) - DEVELOPMENT data, NO WIN

Code: `src/trackA_tumorcell_v2.py`. Output: `output/trackA_tumorcell_v2/result.json` (log: `output/trackA_tumorcell_v2_run.log`). One run.
Protocol identical to `src/trackA_position_loco.py`: 16 patients, 5 cohorts, leave-one-cohort-out, per-patient AUROC (inside vs outside enhancing tumor, malignant cells), paired one-sided Wilcoxon vs Neftel MES-(NPC+OPC). All hyperparameters chosen only by inner leave-one-cohort-out on the 4 training cohorts. Spent test sets (gse273274, patel2024) were not touched. Prior-model per-patient AUROCs are read from `output/trackA_position/result.json`, not re-run.

Ideas
- A Neftel-residual: score = z(Neftel axis) + lam * z(L1 logistic on genes residualised against the Neftel axis). lam=0 is exactly Neftel, so the model can only differ from Neftel if inner-LOCO prefers it (chosen: lam=0.5 in all 5 folds).
- C State-nonlinear: poly-2 logistic / small gradient boosting on the 6 Neftel meta-module scores (chosen: poly-2, C=0.01 in all folds).
- D NMF programs: NMF (k in 8/16/32) on pos/neg parts of within-patient z for the 2000 most-detected genes, ridge logistic on log activations (chosen k=8, C=0.01 in all folds).

| Method | Mean AUROC (16 pts) | Diff vs Neftel | Patients > Neftel | Wilcoxon p (1-sided) | Holm p (3 ideas) |
|---|---:|---:|---:|---:|---:|
| Neftel MES-(NPC+OPC) | 0.798 | - | - | - | - |
| Prior L1 model | 0.818 | +0.020 | 9/16 | 0.281 | - |
| **A Neftel-residual** | **0.816** | +0.018 | 12/16 | 0.080 | 0.239 |
| C State-nonlinear | 0.793 | -0.005 | 8/16 | 0.628 | 0.628 |
| D NMF programs | 0.794 | -0.003 | 10/16 | 0.298 | 0.596 |

Cohort-averaged AUROC (sensitivity): Neftel 0.827, prior 0.846, A 0.845, C 0.824, D 0.824. Per-cohort differences are in result.json.

**Verdict: NO WIN. Uniqueness rule NOT met.** Idea A is the only one that moves in the right direction (+0.018, higher in 12/16 patients), but it does not reach significance (p=0.08 raw, 0.24 after Holm) and is no better than the prior L1 model (0.816 vs 0.818). Ideas C and D are at Neftel level or slightly below: the Neftel axis already carries what the module scores and NMF programs can recover.

Weakest points
- Development data: all 5 cohorts were seen in earlier work, 16 patients only; low power (the best possible p with n=16 needs a consistent gain).
- Idea A contains Neftel by construction, so a small gain is partly a floor effect. Its gain over Neftel is the same size as the prior model's.
- Neftel lists are a third-party copy. NMF inner loops used a smaller cell cap (150/class/patient) for speed.
- No fresh test run. Fresh hold-out pending new data; nothing here is a validated claim.
- Prior-art novelty search for residual-on-published-signature scoring was not done.
