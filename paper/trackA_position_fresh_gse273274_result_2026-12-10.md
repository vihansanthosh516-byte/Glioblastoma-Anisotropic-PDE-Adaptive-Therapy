# Result: position model on fresh GSE273274 (2026-12-10)

Prereg: `paper/trackA_position_fresh_gse273274_prereg_LOCKED_2026-12-10.md` (commit 926135a). Output: `output/trackA_position/fresh_gse273274.json`. One run.

**Verdict: neither REPLICATES nor BEATS NEFTEL is met (only 1 eligible patient; the rule needs >= 2).**

| Patient | Malignant cells (core / surround) | Model AUROC | Neftel MES-(NPC+OPC) AUROC |
|---|---|---:|---:|
| R1 | 0 / 0 | not eligible | not eligible |
| R2 | 6,575 / 4,693 | 0.66 | 0.24 (reversed) |
| R3 | 0 / 0 | not eligible | not eligible |

**Notes.**
- The fixed CNV 7+/10- rule found no malignant cells in R1 and R3. Either these tumors lack the chr7 gain / chr10 loss (possible: the GEO record says "glioma", grade and IDH status not given) or the GMM separation was below the 0.1 floor. Not investigated further on this data, to avoid tuning.
- In R2, the learned model kept the right direction (0.66). Neftel's axis was strongly reversed (0.24): in this patient, the surrounding-tissue tumor cells were MORE mesenchymal than core cells.
- One patient is an anecdote, not evidence. It is consistent with the learned model being more robust than one fixed axis, but it proves nothing.

**Weakest points.** n = 1 eligible; "surrounding tissue" not confirmed as MRI non-enhancing; tumor grade unknown.
**Uniqueness rule: still NOT MET.**
