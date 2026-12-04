# Track A: narrower question shortlist (2026-12-04)

Status: scouting only. Three Haiku literature scouts read abstracts and search passages. Most full texts were not read. No full prior-art search was done. No data were opened. Novelty is unverified for every item.

## Question tree

- Broad Track A: (1) core vs infiltrating tissue from spatial RNA; (2) TMZ response from untreated expression.
  - 1A. Does an edge signal transfer across cohorts? -> E1 below.
  - 1B. Which programs mark the invasive front? -> E2 (neuron-rich niche), E3 (OPC-like).
  - 2A. Which biology beyond MGMT explains resistance? -> MMR + MES panel (low novelty: Ju 2025 already beats MGMT on the same data).
  - 2B. Does resistance evolve predictably? -> T1 below.

## Ranked shortlist

| Rank | Question | Data | Closest prior | Untested part | Main risk |
|---|---|---|---|---|---|
| 1 | **T1.** Does primary-tumor expression (RAD18, MSH6/MMR, T-cell score) predict post-TMZ hypermutation at recurrence? | GLASS paired cohort (accession unverified); GSE174554 | Cheng 2024 Nat Commun 10.1038/s41467-024-45979-5; Wang 2023 Nat Cancer 10.1038/s43018-022-00475-x; McCord 2022 10.3390/cancers14225494 | Prediction from the primary alone with a frozen rule on untouched pairs | Few hypermutant pairs (count unverified); TMZ duration confounds label |
| 2 | **E1.** Does a leave-one-cohort-out edge classifier transfer across public Visium cohorts? | GSE194329; Zenodo 10.5281/zenodo.12624860; Dryad 10.5061/dryad.h70rxwdmj | Zhang 2025 10.1101/2025.09.27.674707; Ravikumar 2025 10.1101/2025.10.17.683110 | Cross-cohort transfer with a fixed benchmark | Close to the past failed regional work; spot mixing; noisy Ivy labels |
| 3 | **E2.** Does a spot-level neuron-rich invasion score predict continuous distance to the edge better than MES scores? | GSE194329; Zenodo 12624860 | Ren 2023 10.1038/s41467-023-36707-6; Harwood 2024 10.1038/s41467-024-52167-y; Chanoch-Myers 2026 10.1038/s41467-026-70470-8 | Continuous distance, not niche categories | Normal-cortex contamination |

Dropped as taken or blocked: spatial niches vs survival (Petitprez 2026), hypoxic ecosystem (Qin 2026), tumor-neuron mimicry (Yuan & Chen 2026), state trajectories (de Jong 2026), primary/recurrent spatial niche shift (no public paired spatial cohort found), PN/MES hybrid score (counter-evidence Hart 2024).

## Unverified

- "GBM-Space 97 sections" was not found on Zenodo by the scout. Check the local ledger accession.
- GLASS hypermutant pair count and access terms.
- Full-text prior art for T1, E1, E2.

## Next step

Count GLASS hypermutant pairs with primary RNA (feasibility gate for T1), then run a full prior-art search on the chosen question before any protocol lock.
