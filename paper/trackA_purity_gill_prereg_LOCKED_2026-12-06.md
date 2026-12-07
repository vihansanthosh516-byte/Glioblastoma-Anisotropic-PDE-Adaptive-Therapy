# Track A: DNA-anchored purity model applied to Gill core vs edge (LOCKED, 2026-12-06)

Model: ridge on within-sample ranks of 3,000 variable genes, trained on 144 TCGA-GBM tumours against ABSOLUTE DNA purity (development 5-fold CV Spearman 0.84, `output/trackA_purity_model/dev_tcga.json`); frozen in `output/trackA_purity_model/purity_model.json`. Code `src/trackA_purity_model.py --gill`; one run; refuses to overwrite `output/trackA_purity_model/gill_result.json`.

Gill GSE59612 was used today for the density test; this purity model and these hypotheses are new. Exposure flagged.

- H1: predicted purity separates enhancing core from non-enhancing edge, AUROC >= 0.75, bootstrap lower bound > 0.5.
- H2: the hypoxia/MES program keeps AUROC >= 0.70 after adjusting for predicted purity.
- Secondary: Saadawy and Bastola after purity adjustment.

Prediction: H1 yes (edge samples contain more normal brain); H2 uncertain.

Weak points: TCGA purity is driven largely by myeloid content (top negative genes CD68, CD33, LAIR1), so "purity" here partly means "few macrophages"; Gill edge samples contain normal brain, which TCGA resections rarely do; platform shift RSEM to FPKM handled by within-sample ranks; samples not patients.
