# Track A: idea sweep with four quick checks (2026-12-31)

Adds to the [angle map](trackA_angle_map_2026-12-31.md) and Codex's [prior-art](https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/blob/codex/purity-aware-check/paper/trackA_purity_prior_art_2026-12-29.md) and [cohort](https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/blob/codex/purity-aware-check/paper/trackA_fresh_cohort_check_2026-12-29.md) notes.

**All checks here are post hoc on the SPENT TCGA-GBM set (172 patients, 91 losses). They choose what to try next. None is evidence that a rule works.** No CPTAC non-GBM file was opened. The frozen A23 rule was not changed or rerun.

## Main finding
The frozen rule still ranks patients well inside each sequencing batch (AUC 0.947 old, 0.938 new). Its **fixed cutoff** did not carry over to the old batch (19 of 32 losses found, against 56 of 59 in the new batch). So the TCGA failure looks like a cutoff problem more than a biology problem.

## Check 1. RNA joined across the deletion: FAILED, drop
Idea: when DNA is cut out, RNA may splice across the gap, giving positive proof of loss. MTAP-ANRIL fusion transcripts are known (13 of 64 melanoma cell lines, [Xie 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4941330/)).
- GDC junction and fusion files are controlled access and were not used. Public recount3/Snaptron counts were used instead. They matched 59 patients, all in the old batch.
- Junctions spanning all of CDKN2A: 1 of 32 losses, 1 of 27 non-losses. None of the 13 missed losses had one ([output](../output/trackA_explore_2026-12-31/junctions.txt)).
- Limit: aligners report a deletion as a junction only below a maximum gap, so larger deletions can be missed. Raw reads could do better but are controlled.

## Check 2. Do normal-cell markers help? No gain in GBM
- The mechanism has support: among true losses, leftover CDKN2A RNA rises with immune markers (Spearman 0.48 old, 0.41 new).
- It did not improve prediction. Repeated cross-validation inside TCGA: three genes alone (CDKN2A, CDKN2B, MTAP) AUC 0.942, Brier 0.082. With normal-cell markers: AUC 0.935, Brier 0.083 ([output](../output/trackA_explore_2026-12-31/admixture.txt)).

## Check 3. A proper mixing model: worse
A nonnegative background model, fitted on training-fold losses only, gave AUC 0.920 against 0.942 for the three genes ([output](../output/trackA_explore_2026-12-31/mixture.txt)).
- Limit: the dilution test in that file is weak. The diluting profile was itself CDKN2A-poor, so it did not add the normal-cell RNA it was meant to add. Do not cite it as a purity test.
- Limit: this is one simple model in one tumour type. Low-purity cancers such as pancreas could differ.

**Meaning for the pending decision.** The purity-aware rule has no visible gain in GBM. Before CPTAC non-GBM is spent on it, check for a gain on TCGA non-GBM as development data.

## Check 4. Let each batch set its own cutoff, with no DNA answers: best lead
Same frozen scores. Only the cutoff changes, using that batch's unlabelled scores ([output](../output/trackA_explore_2026-12-31/selfcut.txt)).

| Frozen score | Fixed cutoff: found / sent | Two-group split: found / sent | Top-54% share: found / sent |
|---|---:|---:|---:|
| constrained (failed rule) | 75/91, 88 | 91/91, 122 | 82/91, 93 |
| CDKN2A alone | 68/91, 78 | 88/91, 106 | 80/91, 93 |
| trio | 87/91, 101 | 90/91, 104 | 84/91, 93 |
| genome-wide elastic net | 81/91, 96 | 86/91, 92 | 86/91, 93 |
| CNAPE refit | 89/91, 113 | 89/91, 108 | 85/91, 93 |
| split | 72/91, 83 | 88/91, 114 | 83/91, 93 |

Weak points:
1. The two batches were chosen after the failure was seen.
2. For the failed rule, part of the gain comes from sending more patients (122 instead of 88).
3. CNAPE and the trio did well with their fixed cutoffs, so they are the bar to beat.
4. With 20 patients per batch, the top-54% version found a median of 89% but only 77% at the 5th percentile. When 75% of a batch truly had loss, it found 71%.
5. **The general method is already published.** [MIX](https://arxiv.org/abs/2612.43741) (Archer and Kelbel, December 2026) resets RNA classifier cutoffs from unlabelled scores with a two-group mixture, in 43 cohorts of inflammatory disease. Equal-variance mixing (BG14) is from 2014. Using it here would be an application, not a new method.

What MIX says it leaves open: use on a single patient, very small or one-class batches, and low-prevalence screening. Its target is balanced accuracy, not a set recall. Its cohorts are not cancer copy number.

## Candidate for a new method (untested; prior art NOT checked)
**Anchor-gene cutoff.** Learn, for each batch, what "deleted" RNA looks like from *other* genes, then place the CDKN2A cutoff from those anchors and aim for a set recall. Anchors could be neighbours lost together with CDKN2A and other genes with known whole-gene losses. It could work where MIX is weak: small batches, batches where nearly everyone or nobody has the loss, and possibly one patient at a time.
Main risk: whole-gene losses elsewhere are rare, so anchors may be too few. It must beat MIX, BG14, the trio and CNAPE on the same data.

## Wider idea list
| Idea | Can we do it now? | View |
|---|---|---|
| Anchor-gene cutoff | Yes, on spent data | **Try first**, after a prior-art check |
| MIX / BG14 on CDKN2A scores | Yes | Required rival, not new |
| Three answers: loss, no loss, can't tell | Yes | Useful add-on. Conformal deferral is published |
| Within-sample gene ranks, no batch needed | Yes | Rival. Rank classifiers are published |
| Combine trio and CNAPE scores | Yes | Cheap baseline, not new |
| Purity-aware locus model, other cancers | Yes, development only | Check the size of the gain first |
| MTAP loss as target (PRMT5 drugs) | Yes, other cancers | Strong use case. Prior art unchecked |
| Ask if the DNA call is wrong when RNA disagrees | Partly | Integration track covers this |
| Cell-line and normal-tissue mixtures with known purity | Yes, public | Good mechanism test. Not patient evidence |
| Test on other brain tumours (TCGA-LGG) | Partly | LGG was used by Integration. Check first |
| CDKN2A exon usage (p16 vs p14ARF) | Public junction counts only | Unchecked. Low counts likely in losses |
| Allele imbalance or intron reads | No, controlled reads | Blocked |
| RNA joined across the deletion | Done | Dropped (check 1) |
| Copy number from methylation arrays as truth | Yes | Could open new GBM cohorts. Search not done |
| Single-cell GBM data as truth for tumour cells | Partly | Small patient counts likely |

## Recommendation
1. Do the prior-art check for the anchor-gene cutoff.
2. If clear, build it on spent CPTAC-GBM and TCGA-GBM, with TCGA non-GBM as development if Vihan agrees.
3. Compare with MIX, BG14, trio, CNAPE and the genome-wide model on the same data. Stop if it does not win.
4. Keep CPTAC non-GBM sealed until one method is frozen and Vihan approves the test.

Scripts: `src/trackA_explore_*.py`. They need the local cache and the Snaptron query results, which are not in git.
