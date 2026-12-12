# Track C: question search, Steps 1-3 (2026-12-11, Claude)

Rule followed: the question comes from inside Track C (GBM treatment, treatment response, outcome prediction such as MGMT and survival). Real patient data only. Sources marked (read) were opened this session; (memory) were not re-read and must be checked before any claim.

## Step 1. Candidate problems (13)

| # | Who has the problem | What goes wrong today | Source |
|---|---|---|---|
| C1 | Clinics without tissue / radiology groups | MRI-based MGMT prediction does not generalize; RSNA-MICCAI 2021 models near chance on external data | Saeed et al. 2023, arXiv 2304.00774 (read, abstract); RSNA-MICCAI 2021 challenge (memory) |
| C2 | Researchers with RNA-only GBM cohorts (CPTAC, HGCC lines, scRNA, GLASS subsets) and labs with failed MGMT assays | MGMT status is missing; bulk MGMT mRNA is used as a proxy but disagrees with the promoter assay in ~15% of tumours; non-tumour cells also express MGMT, so low tumour purity can make a methylated tumour look "high MGMT" | Everhard 2009 Neuro-Oncol PMC2743215 (read, 85% concordance); Kreth 2011 PLoS One PMC3041820 (read, abstract); Alnahhas 2025 Neuro-Oncol Adv PMC12063106 (read, summary); Zhang C 2017 PMID 28148826, purity x MGMT (title only) |
| C3 | Prognostic-model builders | GBM survival models rarely beat age + KPS + MGMT + resection; many published signatures, few externally checked | Many 2024-2025 ML survival papers (search hits, not read); BraTS survival challenge (memory) |
| C4 | Oncologists | Benefit of extended adjuvant TMZ (>6 cycles) | GEINO-14 RCT, Balana 2020 (memory); meta-analyses Alimohammadi 2020, Attarian 2021 (search hits) |
| C5 | Users of CGGA/TCGA | Immortal-time bias when TMZ/RT entered as baseline covariates (our own audit E1) | `paper/trackC_full_problem_audit_2026-12-11.md` E1 |
| C6 | Neuro-oncologists | Pseudoprogression vs true progression after chemoradiation | Brandes 2008 JCO (memory) |
| C7 | Molecular pathology labs | MGMT pyrosequencing "gray zone" cutoff (about 8-12%) | Skarin 2026 PMID 42159893 (title only); Hegi 2019 JAMA Oncol (memory) |
| C8 | Elderly-GBM clinicians | Short-course RT + TMZ choice | Perry 2017 NEJM (memory) |
| C9 | Clinicians | Does delay from surgery to RT start harm survival? Conflicting observational results | Blumenthal 2009 (memory); Burdenko has dates (local data) |
| C10 | Trialists | Interval-censored PFS from irregular MRI visits | Our audit E2 |
| C11 | Clinicians | TMZ benefit modifiers beyond MGMT (predictive, not prognostic) | Kreth 2011 discordant cases (read, abstract) |
| C12 | Radiation oncologists | Predict early death / failure to complete chemoradiation | (memory) |
| C13 | Our project (old lead) | Value-of-information ceiling of signals for TMZ scheduling | Audit section 4 |

## Step 2. Kill checks

| # | Verdict | Reason |
|---|---|---|
| C1 | KILL | Simple baseline (chance/age) near best; Track B lane (MRI) |
| C2 | SURVIVES | Truth label = promoter-methylation assay result (one meaning per cohort). CGGA 693 + 325 have RNA-seq and MGMT pyrosequencing labels on disk. Prior art below has no purity/compartment-aware RNA caller with external validation (search not exhaustive; UNVERIFIED for non-indexed papers) |
| C3 | KILL | Baseline near ceiling; crowded field |
| C4 | KILL | Answered by RCT (GEINO-14); no per-patient cycle data |
| C5 | KILL | No per-patient truth label; no treatment dates in CGGA |
| C6 | KILL | Small public labelled sets; Track B lane |
| C7 | KILL (for now) | Needs continuous assay values + outcomes; not on disk |
| C8 | KILL | Answered by RCT |
| C9 | KILL | Causal question, confounding by indication, KPS missing in Burdenko; no one-meaning label |
| C10 | KILL | Truth only in simulation |
| C11 | KILL | No per-patient truth; non-randomized |
| C12 | KILL (weak) | Age/KPS baseline likely near best; KPS missing in most sets |
| C13 | KILL | Works only in our own simulation |

Prior art for C2 found this session:
- MGMT mRNA alone vs methylation: Everhard 2009 (85% concordance, qPCR), Kreth 2011 (TCGA n = 229 check), Uno 2011.
- Ten-gene RNA classifier for MGMT methylation: Zhang & Zhu 2019 Oncol Rep (PMC6313003, read methods): TCGA 77 samples, internal CV only, no purity term.
- scRNA: Alnahhas 2025: MGMT-expressing cells are fewer in methylated tumours, enriched for mesenchymal genes.
- Purity x MGMT prognosis: Zhang C 2017 (title only).
- Methylation-array callers (MGMT-STP27, Bady 2012/2016) need DNA arrays; not usable on RNA-only data.
- MRI / pathology MGMT predictors: different input; not baselines for an RNA tool.
- GitHub/code index search: no RNA-based MGMT caller package found (UNVERIFIED beyond that index).

## Step 3. Ranking of survivors

Only C2 survives all kill checks. Scores (1-5): usefulness 3 (fills MGMT for RNA-only cohorts and gives Track A an MGMT input), truth clarity 4 (assay label, some assay noise), data 3 (two CGGA batches; test batch about 100-140 GBM, size UNVERIFIED until gate is locked), room above baseline 3 (mRNA alone ~85% concordance; label-noise ceiling unknown).

Next in line if C2 fails: C12 (needs data search), then C7 (needs continuous MGMT data; search TCGA 450K betas + OS).

Blocker logged: TCGA MGMT labels (cBioPortal) not fetched; network call was refused in this session. Not needed for the C2 plan below.

## Status 2026-12-11 (late)
Dev run (`python src/trackC_mgmt_rna.py dev`) was stopped by Claude Code because the PC ran low on memory. No dev result exists yet. Not restarted: waits for the user. Likely slow part: B3 elastic-net (saga, 2000 genes, 50 folds).
