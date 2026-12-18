# Integration v3 on real TCGA — lock (2026-12-18, before the run)

EXPLORATORY application, not a test. The true HR is unknown. Track C already opened TCGA PFI.
Script: src/integration_qba_tcga_v3.py. Design: output/integration_learn_design.json (v3), unchanged.

- Cohort: Track C main cohort (IDH-wt, dx >= 2005, RT + TMZ, ASCAT3 label), endpoint PFI, complete cases on age, MGMT, KPS80.
- Label: CDKN2A ASCAT3. Covariates: age (standardised), MGMT, KPS80. Time in weeks.
- Assumed error grid (fixed now): (se, sp) in {(0.97,0.97), (0.93,0.93), (0.90,0.85)} x false-progression share {0.10, 0.25}.
  Basis: ASCAT3 disagreement 0.033-0.064 vs ABSOLUTE/GISTIC2; pooled PsP share 0.25 (output/integration_qba_real_2026-12-15.json).
- PsP onset timing uses the simulator default (assumption).
- Output: output/integration_tcga_v3_2026-12-18.json. Report all 6 rows; no row is picked after the fact.
