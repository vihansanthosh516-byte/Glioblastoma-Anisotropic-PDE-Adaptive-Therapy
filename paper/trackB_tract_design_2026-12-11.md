# Track B design draft (2026-12-11): Does glioblastoma really spread along white-matter tracts? A controlled test

## v2 changes after independent review (2026-12-11; review found no published metastasis-controlled alignment study, full texts not read)
v1 sections below are kept for the record. v2 overrides them where they differ.
1. **Physics.**
   - Vasogenic edema also spreads by bulk flow through white matter (Reulen 1977, PMID 830812; Ito 1990, PMID 2396539; Kuroiwa 1994, PMID 7976532). So metastasis alignment is expected to be above 0.
   - H1 is now **two-sided**: GBM vs metastasis difference in alignment, with no assumed direction.
   - The simulation negative control is anisotropic edema (Darcy-like spread with fiber-aligned permeability), not isotropic edema.
   - Edema + infiltration mixtures predict the size of the gap.
2. **Primary measure is now k̂.**
   - k̂ is the per-tumor anisotropy of a geodesic distance from the core, with metric M = I + k·e1e1ᵀ: travel is cheaper along fibers.
   - Shortest paths run on a 26-neighbour voxel graph (scipy csgraph Dijkstra).
   - k̂ is the k in a grid (0, 0.5, 1, 2, 4, 8, 16) that best separates FLAIR-abnormal from normal candidate voxels at a fixed reach. Fit = AUC of geodesic distance; report k̂ and ΔAUC(k̂) − AUC(0).
   - The secondary measure is the logistic TPI, using the gradient of a smoothed distance transform, not the nearest core voxel. Also reported: a collapsible effect, the reach ratio along vs across fibers.
   - D_max is fixed a priori at 30 mm.
3. **Per-tumor nulls.** Recompute with (a) the lesion mirrored to the other hemisphere, which keeps the geometry but changes the fibers, and (b) the e1 field randomly rotated. Report observed minus null.
4. **Confounds.**
   - Covariates: slice thickness, plus an in-plane-only variant; distance to gray matter along the path.
   - Primary analysis uses deep white matter only (>10 mm from cortex).
   - CSF is excluded. Periventricular and corpus callosum voxels form their own stratum.
   - Metastases with another lesion within 20 mm are excluded.
5. **Controls.**
   - **Primary control: BraTS-METS 2023**, which uses the same BraTS annotation pipeline. This removes the protocol confound.
   - Yale is the replication set.
   - BraTS-MEN meningioma is a secondary, edema-only control. It sits outside the brain, so geometry differs.
6. **Validity bar.**
   - Pre-specified minimum effect d ≥ 0.3.
   - The GBM-metastasis gap must exceed twice the largest gap between GBM collections (UPENN vs TCGA vs CPTAC). Otherwise the result is inconclusive.
7. **Atlas validation.** Atlas k̂ is checked against patient DTI in the UPENN-GBM DTI subset before the test.
8. **H2 (lower-grade glioma) is dropped as primary.** The LGG "core" is non-enhancing tumor, so it is not comparable. LGG is exploratory only.
9. **Statistics.**
   - Per-tumor estimates; tumor-level regression with covariates; block bootstrap.
   - Propensity-matching sensitivity check.
   - Power: about 0.26 SD detectable two-sided at 80% power (630 vs 140), so bias, not power, is the risk.
10. **Unverified prior art to read before the gate:** Konukoglu 2010 IEEE TMI (anisotropic eikonal margin extrapolation); Unkelbach 2014 PMB; BRIAN 2026 preprint (10.64898/2026.07.30.741684); Altieri 2025 (PMID 40072663).

Status: DRAFT for independent review. No outcome data opened. Replaces the QC candidate (`paper/trackB_solve_gates_2026-12-11.md`), which is shelved (low potential; user decision 2026-12-11).

## 1. The open problem
- Textbook belief: glioma cells invade along white-matter (WM) fibers.
- Evidence in GBM is small and uncontrolled:
  - Esmaeili 2018, Sci Rep, 10.1038/s41598-018-19420-z: n = 56, two pre-treatment scans.
  - Perineural satellitosis 2024, Neuro-Oncol Adv, 10.1093/noajnl/vdad168: n = 78. Reports 30.8% of growth vectors parallel and 22.7% perpendicular to the DTI atlas.
- Counter-evidence: "Low-grade gliomas do not grow along white matter tracts" (Brain Commun 2025, 10.1093/braincomms/fcaf157, n = 43). It reports growth toward the SVZ along radial units instead.
- Missing control: brain metastases make vasogenic edema with no glial invasion, and edema also travels through WM. No study has asked whether GBM's tract alignment exceeds what edema physics and tumor geometry already produce. Checked: Firecrawl research index 2026-12-11, 4 queries; a subagent review found no such study. Full-text check is not done.

## 2. Question
Is the peritumoral FLAIR abnormality of untreated GBM preferentially extended along local fiber directions, beyond the extension seen around untreated brain metastases at matched size, location and tissue? And does the answer differ for lower-grade glioma?

## 3. Measurement: tract-preference index (TPI), one scan
All data are in SRI24 space, 1 mm, 240x240x155 (BraTS pipeline). Fiber direction: SRI24 DTI atlas principal eigenvector e1 and FA (NITRC, CC license), in the same space, with no registration.
- Core C = enhancing + necrotic label. Abnormal region W = whole FLAIR abnormality.
- Candidate voxels: brain voxels outside C, with atlas FA ≥ 0.25 (WM, so e1 is defined), at distance d ≤ D_max from C. D_max = the 95th percentile of the edema reach for that tumor.
- For each candidate voxel v:
  - r(v) = unit vector from the nearest core voxel to v (the radial direction of spread);
  - alignment a(v) = |e1(v) · r(v)|, in [0, 1].
- Per tumor, fit a logistic model: P(v ∈ W) ~ a(v) + spline(d(v)) + FA(v).
- **TPI = the coefficient on a(v)**: the log-odds increase of being abnormal for fully aligned vs fully perpendicular voxels, at the same distance from the core and the same FA. This compares voxels the edema could equally have reached, which removes size and shape.
- Robust variant: the same with a(v) in 3 bins, Mantel-Haenszel within distance rings.

## 4. Positive and negative controls (SIMULATION, labeled as such)
- On the SRI24 atlas, grow tumors with the Fisher-Kolmogorov model, from 50 seeds in WM, under two settings:
  - anisotropic: D = d_w (I + k e1 e1ᵀ), with k in {0, 5, 10};
  - isotropic: k = 0.
- Threshold the simulated density to make a "FLAIR" mask and a core mask.
- Requirement before any real data: TPI is about 0 (95% CI includes 0) for k = 0, and TPI rises with k.
- Also simulate pure "edema" spread: isotropic diffusion from a sphere, with WM/GM diffusivity contrast but no fiber direction. It must give TPI ≈ 0. This checks that tissue contrast alone does not fake alignment.

## 5. Data (open only; spent cohorts excluded)
- **GBM:** BraTS 2021 training cases from UPENN-GBM (+Additional), TCGA-GBM, CPTAC-GBM, IvyGAP and the numbered collections. **Exclude UCSF-PDGM** (spent) and TCGA-LGG. Expected n ≈ 900 (the mapping file gives counts; exact n after QC).
- **Lower-grade glioma:** BraTS 2021 TCGA-LGG cases (108).
- **Metastasis control:**
  - Yale Pretreat-MetsToBrain-Masks (TCIA, CC BY 4.0, 200 patients, untreated, SRI24 1 mm, expert edema/core masks; download via Aspera);
  - or BraTS-METS 2023 (Synapse syn51514107; access terms must be accepted by the account holder).
- **Outcome links (secondary):** UPenn IDH1, MGMT and OS (`data/external/upenn_meta/clin.csv`); TCGA clinical.

## 6. Hypotheses (to be locked in the gate file)
- **H1 (primary):** mean TPI(GBM) > mean TPI(metastasis), in a regression of TPI on group + log core volume + mean FA of candidates + fraction of candidates within 10 mm of cortex. One-sided α = 0.05.
- **H2:** TPI(LGG) vs TPI(GBM): two-sided. This tests the 2025 LGG claim in a different design.
- **H3 (exploratory):** within GBM, TPI vs IDH, MGMT and OS (Cox with age and volume).
- Split: a stratified random 30% development set (method choices only), then 70% test. Seeds fixed; split by sha256 of the case ID.

## 7. Known threats
- **The atlas is not the patient's anatomy:**
  - Mass effect displaces tracts; adjust for core volume.
  - Sensitivity check: drop candidates within 5 mm of the core.
  - Sensitivity check: a large-tumor stratum.
- **Metastasis vs GBM differ in location:** metastases sit at the grey-white junction and GBM in deep WM. Match on mean FA and cortex distance; sensitivity check with propensity matching.
- **The FLAIR label mixes infiltration and edema in both groups.** This is the point of the contrast, but the result is a difference, not a pure infiltration measure.
- **Masks come from different annotation protocols:** BraTS (GBM, LGG) vs Yale (metastases). Both are expert-approved and follow the BraTS label scheme.
- **Multifocal metastases:** use the largest lesion, or per-lesion TPI averaged. Pre-specify the largest lesion.
