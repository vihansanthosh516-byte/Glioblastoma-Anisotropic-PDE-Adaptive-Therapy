# Track A main result: a frozen three-gene RNA rule sends DNA tests first to tumours with whole-gene CDKN2A loss (2027-01-01)

**Status.** Vihan chose this as the Track A write-up on 2027-01-01, after the search for a new method found no open-data route with room. **It is a transfer result and a strong baseline, not a new method. The project's uniqueness rule is not met.** Research on stored public data only. No clinical claim.

## Question
In an archive of tumours with bulk RNA but no DNA test yet, can RNA decide which tumours to send for DNA testing first, so that most tumours with whole-gene CDKN2A loss are found while only a minority are sent?

**DNA truth:** the CDKN2A gene row with minimum = copy number = maximum = 0. Mixed rows are excluded.

## Headline (one locked run, A23-P)
A three-gene rule scores CDKN2A, CDKN2B and MTAP as log2(1+TPM) ([model.json](../output/trackA_pancan_release/model.json)). It was trained, and its cutoff set, on nine TCGA cancers, then frozen before any CPTAC file was opened.

On 1,265 evaluable CPTAC non-brain tumours, it sent **222 (17.5%)** for DNA testing first and found **110 of 126** whole-gene losses. Recall was **0.873**, with a one-sided 95% lower bound of **0.814**.

All five locked pass marks were met ([aggregate.json](../output/trackA_pancan_test/aggregate.json); rules in [prereg](trackA_pancan_prereg_LOCKED_2026-12-30.md), lock `9aa13bc`, start marker `8ab0a13`). An independent recount of the aggregate file confirms the site totals, the exact lower bound, and that 109 losses were the minimum needed to pass. The bound at 108 would have been 0.796 ([readback](../output/trackA_pancan_test_readback.json), [script](../src/trackA_pancan_readback.py)).

![Fig. 1. Losses found per CPTAC site by the frozen three-gene rule](../output/trackA_figures/fig1_sites_cptac.png)

| Pass mark | Needed | Observed |
|---|---:|---:|
| Recall | at least 0.85 | 0.873 |
| One-sided 95% lower bound | at least 0.80 | 0.814 |
| Share sent | at most 0.50 | 0.175 |
| Recall above random sending within site | at least 0.15 | 0.631 |
| Site-stratified enrichment p | at most 0.05 | 4.7e-66 |

**Weakest point: the pass was narrow and uneven.**
- 109 losses were needed, and 110 were found ([write-up](trackA_pancan_result_2026-12-30.md)).
- Three of the four sites with enough patients reached 0.85 on their own: lung squamous 21/21, lung adeno 28/29 and head and neck 19/22. Melanoma reached 26/31 (0.84).
- Pancreas, with too few patients for its own reading, found 9 of 14.
- **Lung carried the pass.** The two lung sites found 49 of 50 losses; all other sites together found 61 of 76 (0.80), below the 0.85 mark ([aggregate.json](../output/trackA_pancan_test/aggregate.json), `sites`).
- **No brain tumours are in this test.** It says nothing new about GBM, where the earlier TCGA test failed.

## Patients in the test (A23-P)

![Fig. 5. Patient flow for the CPTAC non-brain test](../output/trackA_figures/fig5_patient_flow.png)

Flow from [the manifest](../output/trackA_pancan_manifest.json) (`flow`) and [aggregate.json](../output/trackA_pancan_test/aggregate.json); Fig. 5 draws it. 1,981 CPTAC primary samples had matched RNA and DNA files. 234 brain samples and 26 with more than one file were excluded, and the rest were grouped by patient. 41 patients with several distinct file pairs and 8 with a file shared across patients were excluded, leaving **1,318 patients listed** (1,367 before those two steps, by subtraction). 53 with mixed DNA calls were excluded, leaving **1,265 evaluable: 126 whole-gene losses and 1,139 kept.**

| Site | Evaluable | Whole-gene loss (0 copies) | 1 copy | 2 copies | Other kept (min ≥ 1) | Mixed, excluded |
|---|---:|---:|---:|---:|---:|---:|
| Lung squamous | 105 | 21 | 18 | 56 | 10 | 3 |
| Lung adeno | 222 | 29 | 41 | 105 | 47 | 5 |
| Head and neck | 97 | 22 | 13 | 47 | 15 | 13 |
| Skin melanoma | 133 | 31 | 33 | 58 | 11 | 18 |
| Pancreas | 123 | 14 | 22 | 80 | 7 | 7 |
| Stomach | 140 | 7 | 12 | 85 | 36 | 3 |
| Kidney | 219 | 2 | 10 | 132 | 75 | 1 |
| Uterus | 226 | 0 | 4 | 170 | 52 | 3 |
| **Total** | **1,265** | **126** | **153** | **733** | **253** | **53** |

Copy classes come from `dna_by_site`, using the AscatNGS CDKN2A gene row (min, copy number, max). "Other kept" means min ≥ 1 but not a flat 1 or 2 copies (mostly gains).

## The three locked tests of the CDKN2A lane

![Fig. 2. Three locked one-time tests against their pass marks](../output/trackA_figures/fig2_locked_tests.png)

| Test | Data (truth) | Rule | Result | File |
|---|---|---|---|---|
| A23-R, 2026-12-13 | CPTAC GBM, 62 evaluable (AscatNGS) | A23 constrained model, GBM-trained | **Passed triage**: 29 of 30 losses in 37 sent. Superiority over baselines failed | [result](trackA_a23_result_2026-12-13.md), [aggregate](../output/trackA_a23_confirmation/aggregate.json) |
| A23-T, 2026-12-29 | TCGA-GBM, 172 (ASCAT3 on SNP6) | Same frozen model | **Failed**: 75/91 = 0.824, needed 0.85. 88 of 172 sent | [result](trackA_tcga_transfer_result_2026-12-29.md), [aggregate](../output/trackA_tcga_transfer/aggregate.json) |
| A23-P, 2026-12-31 | CPTAC non-brain, 1,265 (AscatNGS) | Three-gene rule, TCGA-trained | **Passed**, pooled, uneven across cancers | as above |

The A23-T failure was diagnosed after the outcome was known (post hoc). The misses sat in an older TCGA sequencing batch (19 of 32 found there, 56 of 59 in the newer batch). The frozen A23 score still ranked well within each batch, but its own fixed cutoff did not carry over. **Cutoff transfer in general did not fail:** two simpler rules with cutoffs frozen on the same CPTAC GBM patients did carry over to TCGA: the three-gene trio (87 of 91 found, 101 sent) and the CNAPE refit (89 of 91 found, 113 sent) ([selfcut.txt](../output/trackA_explore_2026-12-31/selfcut.txt), [idea sweep](trackA_idea_sweep_2026-12-31.md)). CDKN2A alone did not (68 of 91). So the failure was specific to the locked A23 model's cutoff, and the simpler trio would have been the better choice. These are post hoc readings on spent data, not tests ([miss diagnosis](trackA_tcga_miss_diagnosis_2026-12-30.md)).

## Rivals on the same CPTAC tumours (descriptive only; no superiority test was locked)
From [aggregate.json](../output/trackA_pancan_test/aggregate.json):

![Fig. 3. Rivals on the same CPTAC tumours, share found vs share sent](../output/trackA_figures/fig3_rivals_cptac.png)


| Method | Same-site AUC | Found / sent |
|---|---:|---:|
| **Three-gene, TCGA-trained (tested rule)** | 0.954 | 110 / 222 |
| CDKN2A alone, TCGA-trained | 0.938 | 122 / 346 |
| Three-gene, GBM-frozen cutoff | 0.947 | 80 / 113 |
| CNAPE refit, GBM-frozen | 0.939 | 78 / 95 |
| Genome-wide elastic net, GBM-frozen | 0.912 | 8 / 12 |
| A23 constrained, GBM-frozen | 0.879 | 100 / 523 |
| RCANE (published checkpoint) | 0.853 | no fixed cutoff |
| Three-gene, MIX-style per-site cutoff, no labels | 0.954 | 125 / 632 |

**Read this honestly:**
- CDKN2A alone, at its TCGA cutoff, would also have met the marks: 122/126 found, 27% sent. It was not the locked rule, and it sends more tumours.
- The gap between the trio and the CNAPE refit is not clear. The 95% bootstrap interval for the AUC gain is -0.006 to 0.039.
- Cutoffs frozen on GBM did not carry over to other cancers (the GBM-cutoff trio found 80 of 126 here). Within GBM, simple rules' cutoffs did carry from CPTAC to TCGA (see above). So the cutoff has to be learned on the kind of tumour it is used on; here, a cutoff learned across nine cancers worked.

## What was tried and did not work (negative results, kept)

![Fig. 4. Why no new method: room map and MGMT development checks](../output/trackA_figures/fig4_why_no_new_method.png)

- **Purity-aware rule.** On nine TCGA practice cancers (2,771 patients), adding published purity gave no gain, even at low purity. The gain over the trio was -0.0005 AUC, with a 95% interval of -0.0058 to 0.0044 ([gap check](trackA_pancan_gap_2026-12-31.md), [output](../output/trackA_pancan_gap_dev.json)).
- **Reads spanning the deletion in RNA.** 1 of 32 losses had them, against 1 of 27 non-losses ([idea sweep](trackA_idea_sweep_2026-12-31.md)).
- **MGMT promoter methylation from RNA, modelling normal-cell MGMT.** Both development checks said no-go, and no test set was used.
  - TCGA: the new model scored 0.917, below the simple marker model's 0.941 ([output](../output/trackA_mgmt_tcga_dev.json)).
  - CGGA: everything was near chance, and the labels look unreliable ([result](trackA_mgmt_dev_result_2026-12-31.md)).
- **Other RNA-to-DNA questions in GBM.** Copy-number changes are already called by their own gene's RNA, with AUC 0.82-0.99. Point mutations leave almost no signal in processed RNA, at 0.60-0.66 even with 2,000 genes. PTEN protein (RPPA) did not beat RNA ([room map](trackA_room_map_2027-01-01.md), [screen](trackA_question_types_screen_2027-01-01.md)).

## Weak points (all of them)
1. **Not a new method.** RNA calls of CDKN2A loss are published (CNAPE, RCANE), and so is label-free cutoff recalibration (MIX, [arXiv 2612.43741](https://arxiv.org/abs/2612.43741)) ([prior art](trackA_pancan_prior_art_2026-12-31.md)).
   **Closest rival, missed in the first prior-art search:** the public repository [Keyan-Wang/mtap-rna-prediction](https://github.com/Keyan-Wang/mtap-rna-prediction) (code uploaded 2026-11-21, before our lock; manuscript "in preparation", not found published). It fits a three-gene L2 logistic model on the same genes (MTAP, CDKN2A, CDKN2B), trains on TCGA Pan-Cancer Atlas and validates externally on CPTAC. Differences: its target is MTAP deep deletion from GISTIC calls, not whole-gene CDKN2A loss from ASCAT/AscatNGS, and it reports ROC/PR curves, not a locked send-first recall test. Checked 2027-01-02 from its README only; its code and numbers were not run or compared. So our result is a fair locked test of a known idea, not a first.
2. **Narrow and uneven pass.** Two fewer losses would have failed. Pancreas was weak, at 9/14.
3. **Little evidence on unseen cancer types.** 124 of the 126 CPTAC losses came from types also used in training.
4. **The DNA truth differs between training and test:** ASCAT3 on arrays, then AscatNGS on sequencing. Both can be wrong when a sample has few tumour cells.
5. **Patient overlap.** Checked: the test list excludes every patient in the spent CPTAC GBM set by case hash, and no file or file checksum repeats across patients (both enforced in [the manifest script](../src/trackA_pancan_manifest.py)). Not checkable with open files: whether any CPTAC patient also donated to TCGA. The programs share no patient identifier, and a genotype match would need controlled-access reads. Overlap is unlikely (separate programs) but unproven.
6. **Rivals are reimplementations.** CNVkit and CopyKAT were not run on the pan-cancer set. MIX and BG14 were rebuilt from the paper. CNAPE is a refit of its gene map, not the authors' model.
7. **The pathway was adaptive.** The pan-cancer rule was designed after the TCGA-GBM failure. Each test was locked before it ran, but the sequence of questions was not preregistered as a whole.
8. **No clinical claim.** No cost, safety or treatment effect was measured.

## Data now spent for CDKN2A RNA rules
- CPTAC GBM
- TCGA-GBM
- CPTAC non-brain (1,318 listed)
- Nine TCGA non-brain cancers

**Still sealed:**
- CPTAC GBM for MGMT (158)
- CGGA 325 batch

## What can be said
A simple three-gene RNA rule, frozen in advance, carried over from TCGA to CPTAC. Across eight cancer sites, sending about 18% of tumours for DNA testing first would have found about 87% of whole-gene CDKN2A losses. Lung tumours carried much of it (49 of 50 losses found, against 61 of 76 elsewhere), and the test had no brain tumours. It is a solid, reproducible baseline for future methods, not a new method: a public repository already uses the same three genes, from TCGA to CPTAC, for MTAP deletion. In GBM, post hoc, the failure was the locked A23 model's cutoff; simpler rules' cutoffs carried over.

## Figures and legends
Plain journal-style figures, plotted by [src/trackA_final_figures.py](../src/trackA_final_figures.py) from the saved result files only. Files: `output/trackA_figures/fig1-5` as 300-dpi PNG, plus PDF and SVG vector copies. The images carry no titles; use these legends.

**Fig. 1.** Recall of whole-gene CDKN2A deletion per CPTAC cancer site for the frozen three-gene RNA rule (one locked run, 2026-12-31). Bars, recall; error bars, exact (Clopper-Pearson) 95% CI; dashed line, 0.85 pooled recall mark. Hatched sites had too few deletions for a site reading (set before the run). Right columns: deletions found and tumours sent for DNA testing. Uterus (0 deletions, 8/226 sent) not shown. The two lung sites account for 49 of the 110 deletions found; the other sites together reached 61/76 (0.80). Source: `output/trackA_pancan_test/aggregate.json`.

**Fig. 2.** The three locked one-time tests. Circles, recall (filled, pass; open, fail); bar, one-sided 95% lower bound; dotted tick, that test's lower-bound mark (0.70 for the GBM tests, 0.80 for CPTAC non-brain); dashed line, 0.85 recall mark. TCGA GBM failed on recall only. Sources: `output/trackA_a23_confirmation/aggregate.json`, `output/trackA_tcga_transfer/aggregate.json`, `output/trackA_pancan_test/aggregate.json`.

**Fig. 3.** Rules compared on the same 1,265 CPTAC non-brain tumours (descriptive; no superiority test was locked). Filled circle, the tested three-gene rule; open circles, other rules. Dashed line, 0.85 recall mark; dotted line, 50% sent limit. RCANE has no fixed cutoff and is not plotted (same-site AUC 0.853 vs 0.954). Source: `output/trackA_pancan_test/aggregate.json`.

**Fig. 4.** Why no new method was pursued. (a) TCGA GBM (172 tumours): AUC of each gene's own RNA for its DNA change; grey, copy-number changes; white, mutations (number altered in brackets; AUC shown in the stronger direction). (b) MGMT promoter methylation from RNA, development data only: cross-validated AUC on TCGA (array labels, n = 156) and CGGA 693 (pyrosequencing, n = 199); dotted line, chance. The new normal-cell model did not beat the best simple method by the preset 0.05. Sealed sets (CPTAC GBM MGMT, CGGA 325) were not opened. Sources: `output/trackA_room_map_2027-01-01/room.csv`, `output/trackA_mgmt_tcga_dev.json`, `output/trackC_mgmt_rna_dev/dev_cv.json`.

**Fig. 5.** Patient flow for the CPTAC non-brain test (A23-P). Sample-level exclusions come first, then samples are grouped by patient. The 1,367-patient count is derived by adding the patient-level exclusions back to the 1,318 listed. Sources: `output/trackA_pancan_manifest.json` (`flow`), `output/trackA_pancan_test/aggregate.json`.
