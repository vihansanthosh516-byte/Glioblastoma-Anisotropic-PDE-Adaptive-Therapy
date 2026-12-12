# Track B: find-the-question log (Steps 1-3), 2026-12-11

Field: GBM MRI growth, progression, recurrence, segmentation and volume measurement, RANO response.
Rules: no volume-forecast variants; no MU, UCSD, UCSF, LUMIERE, CFB, WAW, Duke, PREDICT-GBM, ACRIN (spent). RHUH counts as exposed (used in H-2, ledger 2ax).

## Step 1. Real problems (16 candidates)

| # | Problem | Who has it / what goes wrong | Source |
|---|---|---|---|
| 1 | **Quality check of black-box automatic tumor masks**: which auto masks will a neuroradiologist change, and by how much | Trials and datasets use auto masks for volumetric RANO (MU-Glioma-Post, LUMIERE DeepBraTumIA). Every mask must be read; tools ship masks only, no model internals. Our own audit C2: masks from different tools are not ground truth | arXiv 2611.30582 (FM/radiomics distance, 2026: "deployed models rarely ship with quality control, and are often black boxes"); QCResUNet (MedIA 2025, 10.1016/j.media.2025.103718); Kofler Deep Quality Estimation (arXiv 2205.10355); audit C2 |
| 2 | **Per-scan error bars on automatic tumor volume** | Volumetric RANO 2.0 uses 40% / 65% thresholds; a single auto volume has no stated error. Track C needs the noise an MRI channel carries | RANO 2.0 (Wen 2023); audit section 4; CONSeg (arXiv 2502.21158) is voxelwise only |
| 3 | Pseudoprogression vs true progression | Clinicians cannot tell early; many models, poor external validation | 3+ meta-analyses in search 2026-12-11 (e.g. "MRI-Based ML to Differentiate True Progression from Pseudoprogression ... Updated Systematic Review") |
| 4 | Automated RANO 2.0 response category | Reader disagreement in trials | "Automated RANO 2.0-Aligned Response Assessment ... External Evaluation Against Expert Annotations"; "AI-based decision support improves reproducibility ..." |
| 5 | Repeatability (minimum detectable change) of auto volumetry | Same-day repeat scans should show 0 change | "Repeatability of Automated Image Segmentation with BraTumIA in Patients with Recurrent GBM" (RIDER); NS-HGlio repeatability |
| 6 | Segmentation with missing sequences | Clinical scans lack FLAIR or T1c | "Robust DL segmentation ... Sparsified Training"; GlioMODA; 20+ methods |
| 7 | Post-treatment segmentation | Cavity, treatment change confuse models | BraTS 2024 post-treatment challenge |
| 8 | Longitudinally consistent segmentation for change | Independent per-scan masks give noisy change (our audit: tools differ by 0.7-1.3 ln units) | "Towards Longitudinal Glioma Segmentation ... nnU-Net"; `output/rano_noise/rano_tool_dependence.json` |
| 9 | Automatic extent of resection | Manual EOR is slow and variable | "DL-based postoperative GBM segmentation and EOR evaluation: development, external validation" |
| 10 | Spatial FLAIR-to-core transition | Where recurrence starts | Track B roadmap 2026-12-10 |
| 11 | Next-scan volume forecast | Growth prediction | Track B history |
| 12 | 2D vs 3D RANO threshold discordance | Sphere assumption converts 25%/50% to 40%/65% | RANO 2.0; "Volumetric MRI-based response assessment ... RANO 2.0 vs mRANO vs RANO" |
| 13 | Optimal scan schedule | When to rescan | Track C overlap |
| 14 | Segmentation failure at specific follow-up timepoints | Models fail more after treatment | "Timepoint-Specific Benchmarking of DL Models for GBM Follow-Up MRI" |
| 15 | Failure detection under site shift | QC ranks sites, not cases | arXiv 2611.30582; "Counterfactual Context Auditing for Glioma Segmentation Failure Detection Across MRI Datasets" |
| 16 | Informative scan timing (clinicians shorten intervals when worried) | Hidden leakage in growth models | audit D1 |

## Step 2. Fast kills

| # | Verdict | Reason |
|---|---|---|
| 1 | **SURVIVES** | Truth = the real neuroradiologist correction (UPENN-GBM: 147 scans with automated STAPLE mask and expert-corrected mask, CC BY 4.0, public mirror `huggingface.co/datasets/MedOtter/UPENN-GBM`). n = 147 > 30. Not used as a QC outcome by Track B (src/109 used the separate AIMI set). Closest prior art tests other organs (2611.30582) or uses synthetic errors / star ratings (QCResUNet, DQE), not real correction size |
| 2 | **SURVIVES, merged into #1** as its second output | Same data and truth (corrected volume) |
| 3 | Killed | n = 41 scans with a PsP/TP flag (`data/external/upenn_meta/avail.csv`, availability column only); heavily published; needs DSC/DTI maps |
| 4 | Killed | Needs longitudinal expert RANO; LUMIERE, CFB, UCSD spent |
| 5 | Killed | Already done (RIDER BraTumIA, NS-HGlio); RIDER n = 19 < 30 |
| 6 | Killed | Crowded; sparsified training is a strong simple baseline |
| 7 | Killed | Crowded challenge; GPU-heavy; UCSD part spent |
| 8 | Killed | Needs longitudinal expert masks; all spent |
| 9 | Killed | Solved to clinical level in several papers; RHUH exposed |
| 10 | Blocked | Needs about 139 patients (audit B2) |
| 11 | Killed | CLOSED by rule |
| 12 | Killed | No truth that means one thing |
| 13 | Killed | Simulation only |
| 14 | Killed | Longitudinal expert labels spent |
| 15 | Backup | Same family as #1; UPenn is one site, so within-site ranking is the right scheme anyway |
| 16 | Killed | Data spent |

## Step 3. Rank of survivors

| Candidate | Use | Truth clarity | Data n | Room above baselines | Pick |
|---|---|---|---|---|---|
| 1+2 Black-box mask QC + per-scan volume error bars | High: triage of reads; error bars feed RANO calls and Track C | High: what the expert actually changed | 147 labeled (+464 auto-only, +BraTS-2021 non-UPenn expert masks as reference) | Unknown (cannot look before gate). Risk: most masks barely changed | **1st** |
| 15 Site-shift failure detection | Medium | High | BraTS 2021 sites | Unknown | 2nd (next if #1 fails) |
| 3 Pseudoprogression | High | Medium | 41 | Low power | 3rd (only with new data) |

Next: gate file `paper/trackB_solve_gates_2026-12-11.md`.
