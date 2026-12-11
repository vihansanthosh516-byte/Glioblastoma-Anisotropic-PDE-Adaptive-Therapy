# Design: tumor-cell position model (Track A, region part) — 2026-12-10

## Intent and why
The user rule asks for a NEW METHOD that beats ALL existing ones on the same data and the same score. Our locked tests found a
real but already-published signal (hypoxia/MES higher in core tumor cells). A single fixed signature is not new. This method
LEARNS, from tumor cells only, which expression pattern marks "inside the enhancing tumor" versus "outside it" (infiltrative /
peritumoral), and it is tested on whole datasets it never saw. The user picked the approach with the biggest upside.

## Goals
1. A model that gives each malignant cell a probability of being from inside vs outside the enhancing tumor.
2. A fair benchmark: leave-one-cohort-out (LOCO) across every labelled tumor-cell cohort we hold, against every existing
   region / state signature we can source, on the same cells and the same score.
3. An honest verdict: does it beat the best existing signature, yes or no.

## Non-goals
- No clinical use, no bulk-biopsy classifier (Approach A is a later step if B wins).
- No new data collection.

## Anti-goals (failure even if the code runs)
- Tuning anything after seeing held-out results.
- Letting cells of a test patient or test cohort leak into training or into feature scaling.
- Reporting cell-level p-values as if cells were independent.

## Constraints
- Human tissue only. Malignant cells only (authors' labels where given, otherwise our fixed CNV 7+/10- rule).
- All of these cohorts were already looked at in earlier tests. That is a bias risk; it must be stated in the result.
- Paths derived from `__file__`; CPU only, local.

## Approaches considered
| | Approach | Trade-off | Picked? |
|---|---|---|---|
| A | Bulk two-axis model (purity + tumor state) | Fits real biopsies, but only one unused bulk set (GSE13276, 5 patients) -> no fair test | No (later) |
| B | Single-cell tumor-cell position model, LOCO benchmark | Data in hand, large fair test; bias risk from prior looks | **Yes** |
| C | Wait for controlled fresh data (EGA GBM-Space etc.) | Cleanest, but weeks-months, uncertain | No (use later as re-check) |

## Data (tumor cells; label 1 = inside enhancing tumor, 0 = outside)
| Cohort | Cells | Inside | Outside | Malignant call |
|---|---|---|---|---|
| Darmanis GSE84465 | Smart-seq2 | Tumor | Periphery | authors |
| Pai GSE286419 | snRNA | Core | Margin | CNV rule |
| Sweden SL040/SL057 | 10x | High fluorescence / Bulk | Periphery (not Cortex) | authors |
| GBmap Wu2020 + Yu2020 | mixed | Core | Periphery | GBmap |
| Wu 2025 GSE274986 | snRNA | TC + TE | PT | CNV rule |
Greenwald Visium is excluded (spots, not cells). A patient enters only with >= 20 malignant cells on each side.

## Method (decided)
- Expression: log2(CP10k+1); each gene z-scored WITHIN PATIENT across that patient's malignant cells (removes batch/platform level).
- Gene universe: genes present in every cohort and detected in >= 5% of malignant cells in the training cohorts (computed inside each LOCO fold).
- Model: L1-regularised logistic regression on the z-scored genes; each patient weighted equally, both sides balanced within patient.
  Regularisation strength picked by leave-one-patient-out inside the training cohorts only (grid fixed in code before the run).
- LOCO: for each cohort, train on the other cohorts, score the held-out cohort.

## Benchmarks (all scored identically: within-patient z, mean with signs)
hypoxia-50 (ours, frozen); Bastola edge signature; Saadawy; Neftel 2019 MES1, MES2, NPC1, NPC2, OPC, AC modules and
MES-minus-(NPC+OPC); Ivy GAP leading-edge vs cellular-tumor genes; Darmanis 2017 infiltrating-cell signature; a random 50-gene null
(1,000 draws, for a reference band). Gene lists sourced from the papers' supplements; any list that cannot be sourced is reported as missing, not invented.

## Score and verdict (locked before the LOCO run)
- Unit = patient. Metric = per-patient AUROC (inside = 1) on held-out cohorts.
- Primary: mean per-patient AUROC of the model vs the BEST benchmark (chosen by mean AUROC across all held-out patients; disclosed as an optimistic choice for the benchmark).
- WIN = model mean AUROC higher than the best benchmark AND one-sided paired Wilcoxon across patients p < 0.05.
- Also reported: per-cohort table; the model's top genes per fold and their stability across folds.

## Novelty check required before any claim
Full prior-art search for cell-level learned GBM region / infiltration classifiers (for example, Darmanis infiltration signature,
GBmap, de Jong 2026, Wu 2025, Mossi 2026). Report what is unverified.

## Left to the builder
File layout (one data-loading module reused from existing test scripts, one model script, one benchmark script), exact regularisation grid,
sourcing of each benchmark gene list.
