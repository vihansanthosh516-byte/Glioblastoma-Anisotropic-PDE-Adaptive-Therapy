# Track A: Ivy GAP purity-adjusted replication — RESULT (2026-12-06)

One locked run (code SHA-256 7ad3682e...b185). Output `output/trackA_purity_model/ivy_result.json`. 10 donors; CT 30, LE 19, IT 24 samples.

## Frozen verdict: NOT REPLICATED (AUROC threshold missed; signal significant)

| Contrast | Purity AUROC | Hypoxia raw | Hypoxia after purity | Within-donor perm p |
|---|---:|---:|---:|---:|
| CT vs LE | 0.995 | 0.960 | **0.619** (needed 0.70) | 0.003 |
| CT vs IT | 0.925 | 0.711 | 0.649 | 0.001 |

Meaning: in microdissected Ivy samples, predicted purity alone almost perfectly separates cellular tumor from leading edge (0.995). The hypoxia/MES program keeps a smaller but significant signal beyond purity (0.62-0.65, p <= 0.003), below the pre-set 0.70 bar.

## Cross-cohort summary for "hypoxia/MES program beyond purity"

| Cohort | Label | Raw | After purity |
|---|---|---:|---:|
| Gill (MRI, bulk) | enhancing vs non-enhancing | 0.89 | 0.83 |
| Ivy GAP (pathologist microdissection) | CT vs LE | 0.96 | 0.62 (p 0.003) |
| Ivy GAP | CT vs IT | 0.71 | 0.65 (p 0.001) |

Consistent direction and significance beyond purity in two cohorts; size varies with how pure the labelled regions are.

Weak points: Ivy partly exposed; purity model trained on TCGA resections; 10 donors.

Blocker for a larger fresh test: Hu et al. 2023 (Synapse syn52256644; 158 multi-region RNA samples with CE / non-enhancing labels, 68-74 patients) requires a Synapse login to download `counts.txt` (anonymous access is read-only, verified 2026-12-06).
