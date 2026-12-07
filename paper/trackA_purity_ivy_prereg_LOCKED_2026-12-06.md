# Track A: does the hypoxia/MES program mark cellular tumor beyond purity? Ivy GAP (LOCKED, 2026-12-06)

Same frozen TCGA DNA-anchored purity model and frozen 50-gene program. Code `src/trackA_purity_model.py --ivy`; one run; refuses to overwrite `output/trackA_purity_model/ivy_result.json`. Ivy GAP was used once before (SenMayo, LE vs CT, 8 donors) and in the integration confirmation; exposure flagged. Labels: pathologist-guided microdissection (CT, IT, LE reference histology).

Primary (replication of the Gill result): CT vs LE, hypoxia program AUROC after purity adjustment >= 0.70 AND within-donor label-permutation one-sided p < 0.05. Secondary: CT vs IT; raw AUROCs.

Prediction: the hypoxia/MES program is high in cellular tumor (necrosis-adjacent hypoxia) and survives purity: REPLICATED.

Weak points: ~10 donors; Ivy CT samples are picked away from necrosis and microvascular proliferation, which may weaken a hypoxia signal; purity model cross-platform.
