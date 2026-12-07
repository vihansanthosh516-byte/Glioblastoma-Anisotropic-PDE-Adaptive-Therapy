# Track A: does the density proxy track DNA purity? TCGA-GBM (LOCKED, 2026-12-06)

Locked before any expression or purity value was compared (only sample ID overlap was counted: 144 primary tumours). Code `src/trackA_tcga_purity_check.py`; one run; refuses to overwrite `output/trackA_tcga_purity/result.json`.

Data: TCGA-GBM Xena HiSeqV2 (log2 RSEM, SHA-256 5cd90a50...), PanCancer ABSOLUTE purity (GDC file 4f277128..., SHA-256 f430a975...). TCGA RNA was used earlier in the integration track (MRI link), never against purity.

Question: is the frozen 50-gene GBM-Space density proxy a measure of tumor-cell content, judged against an independent DNA measure? Do the edge/core signatures also track purity?

- H1 (primary): Spearman rho(proxy, ABSOLUTE purity) >= 0.40 and bootstrap 95% lower bound > 0. SUPPORTED iff H1.
- H2 (secondary): each signature's core score has a CI above 0 with purity.

Weak points: bulk resections, not region samples; ABSOLUTE purity has its own error; TCGA tumours are mostly high purity, so the range is narrow; normal brain contamination and immune infiltrate both lower purity.
