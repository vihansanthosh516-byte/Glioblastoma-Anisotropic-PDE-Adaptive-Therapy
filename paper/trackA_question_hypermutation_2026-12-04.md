# Track A research question: TMZ-induced hypermutation risk (draft, 2026-12-04)

Status: draft question. Not a frozen protocol. No data opened. Novelty checked from abstracts only (see `paper/trackA_niche_questions_2026-12-04.md`).

## Main question

In IDH-wildtype glioblastoma, can untreated primary-tumor expression predict which patients develop temozolomide (TMZ)-induced hypermutation at recurrence better than MGMT promoter status alone?

## Precise form

- **Population:** adult IDH-wildtype GBM with a primary sample before TMZ and a recurrence sample after TMZ.
- **Input (primary only):** RNA expression plus MGMT status and TMZ cycles received (cycles used as a covariate, not as a predictor of interest).
- **Label:** hypermutation at recurrence, defined before data access by a fixed mutation-burden cutoff plus the TMZ mutation signature (SBS11).
- **New method (candidate):** a DNA-repair-capacity score built from mismatch repair (MSH6, MSH2, MLH1, PMS2), translesion synthesis (RAD18) and immune context (T-cell score), combined with MGMT in one pre-registered model.
- **Baselines (all on the same patients and splits):** MGMT status alone; MGMT plus TMZ cycles; total mutation burden at primary; MSH6 expression alone; published TMZ-resistance signatures (e.g. Nam 2023 TMZEP; Ntafoulis 2023 gene set).
- **Primary score:** AUROC on untouched patients, with a bootstrap confidence interval. Pass rule: gain over the best baseline, fixed before scoring.
- **Ablation:** remove each block (MMR, RAD18, immune) and report the loss.

## How it feeds Tracks B and C

- **Track B:** test whether high-risk patients show a different MRI growth pattern at recurrence. Only on patients with MRI in the same cohort; otherwise reported as a separate-cohort association.
- **Track C:** use the risk score as a stratifier in the policy simulation: "continue TMZ" vs "stop TMZ early" for high-risk, MGMT-unmethylated patients. Simulation only. No claim of clinical benefit.

## Gates before any scoring

1. **Feasibility count:** number of GLASS (or other) pairs with primary RNA and recurrence hypermutation status. A minimum count must be fixed before counting outcomes per class.
2. **Full prior-art search:** confirm no paper already predicts recurrence hypermutation from the primary transcriptome.
3. **Protocol lock:** freeze the label cutoff, model, baselines and pass rule before opening any outcome.

## Weakest points

- Hypermutant recurrences may be rare (roughly a minority of treated recurrences; exact rate in public data unverified), which limits power.
- TMZ exposure length confounds the label.
- No cohort with genes, MRI and treatment for the same patients is confirmed yet.
