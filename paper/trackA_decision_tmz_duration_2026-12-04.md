# Track A decision: hypermutation-risk-guided TMZ duration (2026-12-04)

Status: question decided for development coding. Not a confirmatory protocol. GLASS is a development cohort only (see "Spent data").

## Decided question

At diagnosis of IDH-wildtype GBM, can a risk score for TMZ-induced hypermutation identify patients for whom extended adjuvant TMZ (more than 6 cycles) carries more hypermutation risk, so that a risk-guided duration rule (stop at 6 cycles if high risk, otherwise standard care) beats one-size rules in a simulation?

- **Track A (new method):** diagnosis-time risk score = expression of MMR genes (MSH6, MSH2, MLH1, PMS2), RAD18, MKI67 and a MYC-target score, plus MGMT status, with TMZ cycles as an interaction term.
- **Track C:** duration-policy simulation (6 cycles vs 12 cycles vs risk-guided), using the score as the stratifier. Simulation only.
- **Track B:** later. Test whether high-risk patients show different recurrence growth on MRI, only where MRI exists for the same patients.

## Why this, not plain hypermutation prediction

- Prediction of hypermutation from diagnosis features is published: Mu et al. 2023, Sci Transl Med, CELLO2 (10.1126/scitranslmed.adh4181).
- No paper found that links hypermutation risk or MMR status to TMZ duration. Duration trials did not stratify by it: Balana 2020 GEINO 14-01 (10.1093/neuonc/noaa107), Blumenthal 2017 (10.1093/neuonc/nox025), Gupta 2022 meta-analysis (10.1093/nop/npac036). Source: round-1 scout, abstracts only.

## Baselines (same patients, same splits)

1. MGMT status alone.
2. MGMT + TMZ cycles.
3. CELLO2-feature re-implementation (MKI67 expression, MYC gain/MYC-target score, CDKN2A deletion). CELLO2 itself has a web portal only (http://www.wang-lab-hkust.com:3838/cello2/); no code found.
4. Fixed policies in Track C: always 6 cycles; always 12 cycles; MGMT-guided.

## Data (counts only; scripts in `scripts/trackA/`)

GLASS (cBioPortal `difg_glass` + `difg_glass_2019`), IDH-wildtype patients with primary + recurrence: 200.
- TMZ cycles recorded: 141 (<=6: 102; 7-11: 16; >=12: 23). Four patients have 0 cycles; treat 0 as "no TMZ", not as 1-6.
- OS: 186. Post-recurrence survival: 112. MGMT: 51 methylated, 74 unmethylated, 75 missing.
- Hypermutant (2019 flag, else recurrence count >= 361): 20 known.
- Usable for the score (primary RNA + recurrence mutations): 97 pairs, 11-12 hypermutant.

## Spent data and limits (weakest points)

- The cycles x hypermutation cross-tab in GLASS was seen during feasibility (<=6: 8/95; 7-11: 2/11; >=12: 6/21). Any GLASS test of "more cycles, more hypermutation" is now exploratory, not confirmatory.
- CELLO2's 544 pairs may include GLASS (unverified; full text and supplement not read).
- 11-12 events limit the score; any AUROC will have a wide interval.
- Observational data do not show that extended TMZ harms anyone; existing trials and cohorts show benefit or no effect. The policy claim rests on the simulation.
- Most hypermutation is acquired during TMZ, so a diagnosis-time score may be weak.
- An untouched external cohort with paired RNA, cycles and hypermutation is not yet identified. This is the blocker for any positive claim.

## Coding plan (next)

1. Track A: GLASS loader (expression for 97 pairs), feature builder, nested leave-out CV for score vs baselines 1-3. Development only.
2. Track C: plug the score into the policy simulator as a stratifier; per-cycle hypermutation hazard set from literature, with GLASS rates as a labelled exploratory sensitivity.
3. In parallel: search for an external validation cohort (e.g., GLASS-NL / Hoogstrate 2023, 10.1016/j.ccell.2023.02.019; access unverified).
