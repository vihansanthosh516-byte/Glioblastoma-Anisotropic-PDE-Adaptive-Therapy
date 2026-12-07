# Track A: does tumor-cell content explain MRI core vs edge expression? Gill GSE59612 (LOCKED, 2026-12-06)

Locked before any expression value was scored (only file headers, row names and sample counts were read). Code `src/trackA_gill_density_test.py` (hash in result). One run; refuses to overwrite `output/trackA_gill_density/result.json`.

## Question (proposed to Dr. Rockney)

How much of the core-vs-edge expression difference in glioblastoma is explained by tumor-cell content, and does any edge signal remain after accounting for it?

## Data

Gill et al., PNAS 2014, GEO GSE59612 (human patient tissue, MRI-localized biopsies). 39 contrast-enhancing (core) and 36 non-enhancing FLAIR+ (edge) glioma samples from 27 patients, plus 17 non-neoplastic brain samples. FPKM files SHA-256 31c133e6..., 60decb5c..., 04c8ee3b.... Never analysed in this project (only screened, 2026-11-13).

## Scores (no region label used to build any score)

- Tumor content A: 50-gene density proxy frozen on GBM-Space (`output/trackA_density_adjusted_edge/density_proxy_genes.json`).
- Tumor content B: 100 genes highest in all glioma samples vs normal brain (labels CE/NE not used).
- Signatures: Saadawy 2026 leading-edge vs cellular-core; Bastola edge/core. Score = mean z with direction, higher = core.
- Adjusted = residual after linear regression on tumor content B (and A, secondary).
Genes kept if FPKM > 1 in at least 20% of glioma samples. log2(FPKM + 1).

## Hypotheses and decision

- H1: tumor content B separates core from edge, AUROC >= 0.80 with 95% bootstrap lower bound > 0.5.
- H2: for both signatures, adjustment moves AUROC toward 0.5.
- H3 (secondary): after adjustment, both signature CIs include 0.5 (no edge signal left).
- SUPPORTED iff H1 and H2.

Prediction from GBM-Space development: SUPPORTED; Saadawy raw below 0.5.

## Weak points

- Samples, not patients, are the unit; the GEO files give no patient crosswalk, so samples from one patient are not independent and the bootstrap CI is too narrow.
- Enhancement on MRI is a proxy for core, not a pathologist label; non-enhancing regions mix infiltrated and reactive brain.
- Tumor content B uses normal brain, so it partly measures "tumor vs brain", which overlaps with core vs edge by definition. Content A (frozen elsewhere) is the less circular check.

## Deviation 1 (2026-12-06): loader fix, logic unchanged

The first run stopped while reading the files, before any score was computed (no output written). One row's gene name contains a tab ("TRAV14<tab>DV4.1"), so its values did not parse. Fix: skip rows whose values do not parse (this one T-cell receptor row). Nothing else changed.
