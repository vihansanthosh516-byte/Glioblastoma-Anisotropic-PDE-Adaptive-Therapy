# Track B solve gates, 2026-12-11: black-box quality check of automatic GBM tumor masks

Written before any outcome data (expert-corrected masks) was opened. Candidate log: `paper/trackB_candidates_2026-12-11.md`.

## 1. Problem
Automatic tumor masks are used for volumetric response assessment (RANO 2.0). Tools and public datasets ship only the mask, not model internals. A reader must check every mask. Nobody has tested, on real expert corrections in GBM, which existing quality-check (QC) score best predicts **how much a neuroradiologist will change the mask**. A good score lets readers skip good masks and gives each automatic volume an error bar.

## 2. Truth label (one meaning)
For each scan: the automatic mask (`automated_segm`, STAPLE fusion of BraTS models) and the same mask after neuroradiologist review and correction (`images_segm`). Both are in SRI24 space, 240x240x155, 1 mm.
- Regions: WT = {1,2,4}, TC = {1,4}, ET = {4}.
- Dice per region; both empty = 1; one empty = 0.
- **Risk (primary truth) = 1 − mean(Dice_WT, Dice_TC, Dice_ET)** = how much the expert changed the mask.
- Secondary truth: corrected TC and ET volume (mm³).

## 3. Data and n
- UPENN-GBM (TCIA, CC BY 4.0; mirror `huggingface.co/datasets/MedOtter/UPENN-GBM`). 147 baseline scans (147 patients) have both masks. 464 more scans have only the auto mask (no truth; usable as unlabeled reference).
- Reference set for distance / atlas methods and for training learned baselines: BraTS 2021 expert masks and images (`data/brats`, 1,251 cases), **minus every case mapped to UPENN-GBM** (`data/external/brats2021_map/BraTS2021_MappingToTCIA.xlsx`), because UPenn cases are inside BraTS 2021.
- Prior Track B exposure: `src/109_upenn_rater_noise.py` used a different set (AIMI/BAMF masks, 55 patients). Integration used BraTS-mask volumes of UPenn for survival. The auto-vs-corrected difference of these 147 scans has never been computed in this repo.

## 4. Dev/test split (outcome-blind, done)
sha256("trackB-qc-2026-12-11|" + patient ID), first hex digit 0-7 = dev. **Dev 75, test 72** (`output/trackB_qc/split.json`, made by `src/trackB_qc_split_power.py` from the file list only). Test-set corrected masks are not read until the lock commit.

## 5. Power (SIMULATION ONLY, `output/trackB_qc/power_sim.json`)
n_test = 72, heavy-tailed risk, paired bootstrap on AURC:

| baseline rank-corr | method rank-corr | power |
|---|---|---|
| 0.3 | 0.4 / 0.5 / 0.6 | 0.19 / 0.41 / 0.81 |
| 0.5 | 0.6 / 0.7 / 0.8 | 0.23 / 0.72 / 0.98 |

The test **can** pass, but only for a large gain (about +0.25 to +0.3 in rank correlation over the best baseline). A small gain will fail. This is accepted up front.

## 6. Prior art (every method found; search 2026-12-11, Firecrawl research index + web)
| Method | Needs | Run here? |
|---|---|---|
| Mask heuristics (volume, component count) | mask | Yes (B1) |
| Radiomic-shape Mahalanobis distance to a labeled reference (arXiv 2611.30582, 2026) | mask + reference | Yes (B2) |
| Foundation-model (DINOv3) mask-aware distance (arXiv 2611.30582) | image + mask + FM weights | Yes if weights load on CPU (B3); else record why |
| Atlas reverse classification accuracy, RCA (Robinson 2017/2019); ConfIC-RCA (2025) | image + mask + reference | Yes, simplified: shared SRI24 space, no registration (B4) |
| Learned quality regressor (QCResUNet, MedIA 2025; Kofler DQE arXiv 2205.10355; SegQC 2024) | training on (image, mask, Dice) | Yes as a light version: gradient boosting on image+mask features, trained on BraTS non-UPenn with synthetic mask errors (B5). Original networks: not run (no CPU-feasible released weights found; UNVERIFIED) |
| Pairwise Dice with an independent segmenter (best in Zenk et al. benchmark, failure detection) | a second model | Yes if CPU time allows, with the project nnU-Net (B6); else record |
| Conformal uncertainty ratio (CONSeg, arXiv 2502.21158) | model softmax | Yes from the B6 model's softmax if B6 runs (B7) |
| Diffusion-based QC (2025), MID mask-image divergence | trained generative model | Not run (training cost); listed |
| Random order (floor) and truth order (ceiling) | — | Yes |

Closest prior art: 2611.30582 (black-box, but prostate and hippocampus, synthetic shift); CONSeg (UPenn, but its own UNet and Dice vs uncertainty only); DQE (star ratings, not real corrections). None found that predicts the size of real expert corrections of GBM masks. Not fully checked: Google Scholar full texts, GitHub issues.

## 7. New method (built on dev only, at most 5 variants, all listed in the dev log)
Image-evidence consistency: score how much the image itself disagrees with each mask boundary (enhancing signal on T1-Gd just outside ET, non-enhancing voxels inside ET, FLAIR/T2 hyperintensity outside WT, label nesting errors), using intensity models fit on the scan's own mask. Combined with the shape distance. No weights fit on UPenn truth beyond choosing among the listed variants on dev.

## 8. Pass rule (primary)
On the 72 test scans: **AURC of the method < AURC of every baseline that ran, AND the 95% paired bootstrap CI (10,000 patient resamples) of AURC_method − AURC_best-baseline-on-test is entirely below 0.**
Secondary (reported, not part of pass): Spearman; AUROC for major correction (mean Dice < 0.90); 90% conformal interval for corrected TC volume (log scale) calibrated on dev: coverage and median width vs constant-width split conformal.

## 9. After the test
Pass → `paper/trackB_SOLVED_<date>.md`. Fail → log, no retuning on test, go back to the candidate list (next: #15 site-shift failure detection).

## 10. Weakest points (known now)
- n_test = 72: power only for large gains.
- How the 147 corrected scans were chosen is not stated by the data release. If chosen for being bad or good, results may not transfer.
- One site; one corrected mask per scan (reader not named); STAPLE masks may already be good, so most risk values may be near 0.
- Auto masks come from BraTS-trained models and UPenn is in BraTS 2021.
