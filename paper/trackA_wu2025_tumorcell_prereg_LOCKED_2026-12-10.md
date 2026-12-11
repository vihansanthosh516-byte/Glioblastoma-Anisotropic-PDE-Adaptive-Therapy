# Track A locked pre-registration: tumor-cell-only core vs peritumoral, Wu et al. Dev Cell 2025 multiome (GSE274986) (2026-12-10)

**Data.** GEO GSE274986 snRNA (+snATAC, not used), MRI-guided neuronavigated regional sampling.
Region labels from the paper's Table S1 (`data/external/gse274987/mmc2.xlsx`, user-downloaded 2026-12-10):
PT = peritumoral (outside the gadolinium-enhancing border, usually in T2-FLAIR); TE = tumor edge (at the enhancing border);
TC = tumor core. FRESH data (never used in this project).
Locked after reading Table S1 and GEO sample titles only, before any expression value was read. One run.

**Samples used (multiome only; GSM title = Table S1 ID).**
6419: A PT, B PT, C TC, D TC. 6425: A PT, C TE, D TE, E TC, F PT, G PT. 6434: A TC (descriptive only).
6467: A PT, B PT, C PT, D TC, E TC, F PT. 6509: A PT, B TE, C TC, D TC, E PT. 6514: A TE, B TC, C TC, D PT.
The older Evercode snRNA set (GSE274987) is NOT used: its GEO sample letters do not match Table S1 (for example 6237 has A/C/D/F on GEO versus A-D in the table).

**Malignant call.** Same fixed rule as `paper/trackA_pai_tumorcell_prereg_LOCKED_2026-12-10.md`, applied per patient
(all that patient's samples pooled): Gene Expression features only; nuclei >= 500 counts; log2 CP10k+1; genes in >= 10% nuclei;
CNV score = mean z(chr7) - mean z(chr10) (chromosomes from GPL10558.annot); 2-component GMM (seed 0); malignant = posterior >= 0.95;
patient excluded if component means differ by < 0.1.

**Score.** Frozen 50-gene hypoxia/MES program, z-scored within patient across malignant nuclei; mean.

**Primary (unit = patient).** Contrast TC (1) vs PT (0) within malignant nuclei. Eligible = >= 20 malignant nuclei in TC and in PT
(candidates 6419, 6425, 6467, 6509, 6514). PASS = core > PT (AUROC > 0.5) in every eligible patient with one-sided sign test p < 0.05
(needs >= 5 eligible patients, all positive) AND stratified AUROC (weights n_TC*n_PT) >= 0.60.

**Secondary.** TC vs TE and TE vs PT AUROCs where available; per-patient Spearman of score vs region rank (TC 2, TE 1, PT 0);
malignant fraction per region (sanity check: lowest in PT); Bastola, Saadawy, cell-cycle control.

**Weak points stated in advance.** Simple CNV call (no normal reference). Nuclear RNA. Prior art already reports this gradient
(including this same cohort's paper: infiltrating PT cells are OPC/NPC-like), so this is replication. Malignant-only removes admixture,
not microenvironment effects.
