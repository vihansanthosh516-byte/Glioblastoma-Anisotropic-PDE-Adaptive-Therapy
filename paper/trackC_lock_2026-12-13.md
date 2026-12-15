# Track C loop 4: LOCK (light pre-registration, author use only)

Plan: `paper/trackC_plan_loop4_2026-12-13.md` (SHA-256 `3015f7b1b713dcb90362db1cd840f3f367a1b68b697e422ce9c8895f1302ecc4`).
Rules and the 16 implementation choices: `paper/trackC_lock_DRAFT_2026-12-13.md` (SHA-256 `64594e022cb89c3a28f2a60cc10dee91e971b0d24c480c8053aefc15414fb1e7`), confirmed as written (see Deviations).
Written 2026-12-15 by the build agent, from the draft template, on the user's decision relayed by the coordinator. No TCGA outcome value has been read by any Track C loop-4 code. CPTAC PDC000446 was not touched.

## Gate fields (read by `check_lock` in `src/trackC_cdkn2a_common.py`)

REGISTRATION_URL: https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/releases/tag/prereg-light-2026-12-15
REGISTRATION_TIMESTAMP: 2026-12-15T06:43:30Z
PREREG_TYPE: light (public git tag; author use only)
ANALYSIS_CODE_SHA256: b9115ae3d1a12dcb97e43b98200e97482176545cf7225ac6bd5a2fc3a0478ae9
PRELOCK_COUNTS_JSON: output/trackC_prelock_counts_2026-12-15.json
PRELOCK_COUNTS_SHA256: c8fa856ae0ea1f70c96388284cb1f9eab129517f68eae646a220ac1cc1104431
PRECISION_GATE_JSON: output/trackC_prelock_precision_gate_planning_2026-12-15.json
PRECISION_GATE_SHA256: 88c2388bd2133dcb2ca41edb9f4fc453d002755ff0a803fcd21c8c673ade9832
GATE_MODE: planning
EXPOSURE_CHECK: confirmatory-unblinded
GIT_TAG: trackC-prereg-loop4

`REGISTRATION_TIMESTAMP` is when this file was written. The binding public timestamp is the creation time of the GitHub tag `prereg-light-2026-12-15`. Before reading outcomes, the gate requires both local git tags `trackC-prereg-loop4` and `prereg-light-2026-12-15`. It also requires `ANALYSIS_CODE_SHA256` to equal the LF-normalised hash of `trackC_cdkn2a_{common,stats,cohort,precision_gate,analysis}.py`, and both JSON hashes to match.

## Input data hashes (pre-lock caches; GDC Data Release 46.0, 2026-08-10)

| File | SHA-256 |
|---|---|
| `data/trackC_cdkn2a/cn_gene_level_ascat3.csv` | `357b9028db84d1bca04dbe16340e45be16b43e0d4125e8515c4729f0237000ba` |
| `data/trackC_cdkn2a/cn_gene_level_ascat2.csv` | `b7d40faba758c09c7c2671fe04cdc5e5ed7cb73a1820b0a30c83b506909747d8` |
| `data/trackC_cdkn2a/cn_gene_level_absolute.csv` | `e7bea7e979693982698b0a6d2dc462fd9bba3435a0d7d463c0cc962d3c44e605` |
| `data/trackC_cdkn2a/gistic_cdkn2a.csv` | `bde28ca96ea5f32587ab58233c39120ec17999abd35e381ac6c94f7b1b555fe4` |
| `data/trackC_cdkn2a/mgmt_cbioportal.csv` | `6e2d81f8d356b1e36a1a2064552f163ca4f320254fcdba93ccf89eceac462e06` |
| `data/trackC_cdkn2a/idh_cbioportal.json` | `f181c326740b9f3d16d98130211eb87f52aadb6a3ba2de7c161f9e4ed3cd69b6` |
| `data/trackC_cdkn2a/star_primary_cases.json` | `478a3aa301a2dd45ed40924e804420a171798330ba3dc8a7fc862ced607bb68e` |
| `data/trackC_cdkn2a/manifest.json` | `b2f62159b54ce00b27e3d1507cfc2329a3a917a47b65fbd4ca2552f838f5fcef` |
| `data/tcga_gbm_clinical.csv` (allowlisted columns only pre-lock) | `4353360ff0e2e868af15e6e0b8cca8158baff3cb9ed265f4e4c2b83ce0b96e25` |
| `output/trackC_covariates_for_integration_2026-12-15.json` (D9 export) | `dc3aafff1a3e382f42f4782ec561059c1a33718e072c391fdd7408235ac33741` |

## Pre-lock results (counts only, no outcomes), from `output/trackC_prelock_counts_2026-12-15.json`

- Cohort (IDH-wt, ≥ 2005, RT + TMZ, ASCAT3 label): **n = 143**, the same as F2. All-comers estimand (a): n = 218.
- Item 1: ASCAT3 CDKN2A homozygous deletion in **80 of 143** (0.559; the planning placeholder was 0.57).
- Item 2: |S_a| ABSOLUTE 137, GISTIC 140 (ASCAT2 139, descriptive). With STAR RNA: 105 / 107 of 108.
- Item 3 / **C0**:
  - ASCAT3 vs ABSOLUTE: n = 137, both deleted 77, ASCAT3-only 0, ABSOLUTE-only 9, neither 51. Discordant 9, kappa 0.864.
  - ASCAT3 vs GISTIC: n = 140, 69 / 8 / 10 / 53. Discordant 18, kappa 0.740.
  - All three callers present: 137 patients, of whom 118 are unanimous.
- Item 4: MGMT available 126/143 (56 methylated). KPS available 119/143 (16.8% missing, so KPS is kept). Complete-case n = 104. 13 sites → 10 clusters after merging; fewer than 20 clusters, so the **bootstrap unit is the patient**.
- Feasibility stop: not triggered (both |S_a| ≥ 100).
- **Precision gate (planning mode):** C1 is **not estimable for either label**. ABSOLUTE: projected half-width 0.24 > 0.223, and 6.5 expected discordant events < 10. GISTIC: half-width 0.313 > 0.223 (13.4 expected discordant events). So the paper is **C0 + C2**, as plan s5 allows.

## Exposure check (lock step 1)

Commands run on 2026-12-15:

```
$ git log --all -i -G "cdkn2a" --oneline -- "*.py"
27 commits (Track A A23/RNA/hypermutation work, Integration QBA/feasibility, Track C loop-4 build, f573cfa "Complete Track C pipeline and multi-patient 4D dashboards")
$ git grep -l -i --all-match -e cdkn2a -e "cox\|hazard\|kaplan\|lifelines\|coxph" -e "tcga" -- "*.py"
src/integration_qba_io.py
src/integration_qba_pipeline.py
src/integration_qba_sim.py
src/trackC_cdkn2a_analysis.py
```

- The three integration_qba files fit Cox models on **synthetic** data only. `integration_qba_io.py` refuses outcome-named keys and requires `contains_outcomes: false`.
- `trackC_cdkn2a_analysis.py` is this study's sealed code.
- No committed code fits a TCGA CDKN2A survival model.

The user's answer on whether they have viewed cBioPortal CDKN2A survival curves was **not provided**. The plan s11 rule is "unresolved → confirmatory-unblinded", so `EXPOSURE_CHECK: confirmatory-unblinded`. If the user confirms before tagging that they have never seen such curves, this line may be changed to `unexposed`.

## Deviations from the plan

1. **Registration:** OSF/AsPredicted is replaced by a light pre-registration, the public GitHub release tag `prereg-light-2026-12-15` (user decision 2026-12-15). The research is for the user only. The gate code was changed to accept a GitHub release-tag URL and to require that tag locally.
2. **Item 5 skipped** (user chose no outcome peek). The precision gate therefore uses the F2 planning events (125.8 at risk and 107 events after the 3-month landmark, same for OS and PFI) instead of observed totals. `GATE_MODE: planning` declares this, and the analysis accepts a planning-mode gate only when the lock declares it. Effect: the gate decision (C1 not estimable for both labels) rests on assumed event counts. For ABSOLUTE the discordant-event criterion fails by a wide margin (6.5 vs 10). For GISTIC only the half-width criterion fails (0.313 vs 0.223).
3. **PubMed / Europe PMC searches (lock step 3) were not run.** The prior-art claim stays as in plan s10, with its listed unverified items.
4. **The 16 open implementation choices** in the draft (section 3) are confirmed as written, including the numpy replacements for R `mice`/`coxphf`/`coxphw` (equality with R not verified), the 91-day landmark, the `min_copy_number == 0` rule, and C1 needing the gate to pass for both endpoints.
5. **The RNA label is not computed** (no locked Track A rule was found). RNA is descriptive only in the plan.
6. **ASCAT purity is not in the D9 export**; only ABSOLUTE purity is.

## Run (not yet executed)

After both tags exist: `.venv\Scripts\python.exe -W ignore src\trackC_cdkn2a_analysis.py --real --workers 8`. It runs once and writes `output/trackC_postlock_loop4/`. It refuses if that folder exists. Expected about 25 min.
