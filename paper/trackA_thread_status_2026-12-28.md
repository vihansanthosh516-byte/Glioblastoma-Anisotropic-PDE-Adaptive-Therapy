# Track A status · 2026-12-28 (thread handoff, no new analysis)

Read-only catch-up. No data opened, no test run, no rule changed.

## Where it stands
- Current lane: GLASS exome assay triage. Can same-specimen bulk RNA pick which primary GBM specimens to send for DNA confirmation of the GLASS CDKN2A high-level deletion call (hlvl_call = -2)? Draft protocol only ([protocol](trackA_glass_assay_protocol_2026-12-28.md)). Carries the [A23-R](trackA_a23_prereg_R_2026-12-12.md) pass rules forward unchanged.
- Cohort upper bound: 71 first-surgery grade IV IDH-wt GBM with WXS+RNA metadata; 47 if the largest source is removed; minimum is 50 ([output](../output/trackA_glass_exome_2026-12-26.json)). Weak point: only 21 can drop out before the count fails, and no QC or pretreatment check has been run on real rows yet ([QC preflight](../output/trackA_glass_qc_preflight_2026-12-28.json), synthetic only).
- GLASS molecular files stay sealed.

## Open gates (all must close before a lock)
1. DNA label: per-aliquot deep cutoff is not in the documented gene table, so a missing or non-evaluable negative cannot be told apart ([sources](trackA_glass_sources_2026-12-28.md)). Needs a custodian answer or a validated rebuild from segments.
2. DNA truth: exon-only data cannot prove whole-gene deletion (counterexample in [measurement gate](trackA_measurement_gate_2026-12-28.md)). No independent matched-DNA benchmark found.
3. RNA: GLASS uses kallisto; frozen scorer needs STAR + GENCODE v36. Needs an identical-read comparison (candidate GSE223064, 30.5 GB).
4. Mandatory baselines CNAPE and RCANE must run; CNVkit and CopyKAT not installed.

## Earlier December results (all failed or no win; kept)
- A23-R (CPTAC): triage rule PASSED once on 2026-12-13 (29/30 losses caught, 37/62 sent first); new-model superiority FAILED ([result](trackA_a23_result_2026-12-13.md)). The 12-12 feasibility stop was before the redesign.
- Tumor-cell position v2: no win vs Neftel (best +0.018 AUROC, Holm p 0.24) ([result](trackA_tumorcell_v2_result_2026-12-11.md)).
- Wu 2025 tumor-cell test: fail, 4 eligible patients vs 5 needed ([result](trackA_wu2025_tumorcell_result_2026-12-10.md)).
- TCGA purity: 50-gene density proxy is not a purity measure, rho -0.17 ([result](trackA_tcga_purity_result_2026-12-06.md)).
- Uniqueness rule not met by any Track A method.

## Loose ends
- Nam 2023 metadata request (jgwang@ust.hk) is still a draft; no sent copy found in Gmail on 2026-12-28.
- START_HERE.md has no Track A entry after mid-November.
- The cloud container cannot reach Synapse, ENA or Ensembl; GLASS and read work has to run on the PC or after those hosts are allowed.

## Public gene tables Track A code reads (for Integration's rowfix)
GEO: GSE7696, GSE59612, GSE84465, GSE116520, GSE237183, GSE272042, GSE273274, GSE274910, GSE274986, GSE286419, GSE318562, GSE318564.
Synapse: syn52256644 (Hu), syn51858131 and syn51862316 (Patel 2024), GLASS syn69931127/syn69931132/syn69931152 (clinical, metadata only).
CPTAC PDC: PDC000204, PDC000446, PDC000546, PDC000552.
Source: grep of accessions in src/trackA_*.py. Mentioned but not read by code are left out.
