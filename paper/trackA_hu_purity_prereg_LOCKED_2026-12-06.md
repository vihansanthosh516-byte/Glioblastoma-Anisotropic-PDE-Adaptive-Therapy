# Track A: hypoxia/MES program beyond DNA purity on Hu et al. 2023 (LOCKED, 2026-12-06)

Locked before any expression value was compared with labels or purity (only sample counts and label presence were read). Code `src/trackA_hu_purity_test.py`; one run; refuses to overwrite `output/trackA_hu_purity/result.json`.

## Data

Hu et al., Nat Commun 2023 (doi 10.1038/s41467-023-41559-1). RNA-seq raw counts from Synapse syn52256644 (`counts.txt`, SHA-256 9e7a356e..., downloaded with the user's token). Per-sample labels from Supplementary Data 1, sheet "2 Case Assay": MRI contrast-enhancing (CE) vs non-enhancing (NE) stereotactic biopsy, diagnosis, IDH status, and **WES-inferred tumor purity** (a DNA measure, independent of expression). Ensembl IDs mapped to symbols via Ensembl REST (`ensg_to_symbol.json`).

Eligible: GBM, IDH-wildtype, CE or NE, RNA-seq, WES purity present: 108 samples (67 CE, 41 NE), 29 patients, 13 with both CE and NE.

Exposure: Hu 2023 was used in integration Gate 1b through the authors' pathway-class table only (MRI vs pathway scores). Its expression matrix and purity were never analysed.

## Primary hypothesis (replication of Gill 0.83 and Ivy 0.62)

The frozen 50-gene hypoxia/MES program separates CE from NE after linear adjustment for WES DNA purity: AUROC >= 0.70 AND one-sided within-patient permutation p < 0.05. REPLICATED iff both.

Secondary: raw AUROC; WES purity AUROC; RNA purity model (TCGA-trained) vs WES purity correlation (external check of that model); adjustment for RNA purity; Saadawy and Bastola raw and WES-adjusted.

## Weak points

- Within-patient permutation only reshuffles the 13 patients with both labels; the other 16 contribute fixed labels.
- WES purity has its own error and may miss non-malignant cells with no copy-number change.
- Samples per patient vary (biopsies are not independent).
