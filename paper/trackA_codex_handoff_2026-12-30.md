# Codex handoff prompt: Track A next step (2026-12-30)

Paste everything below the line into Codex. Use repo `vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy`, branch `claude/project-thread-ci5bfo`.

---

You are continuing Track A of a glioblastoma computational-biology project. Read `CLAUDE.md` and `AGENTS.md` first and follow them. The key rules:
- Every number cites a file in the repo.
- State the weakest point beside every result.
- Never retune on a spent test set, and keep every negative result.
- Check prior art and power BEFORE writing method code.
- Write in plain words.

## Where Track A stands (read these files)
1. `paper/trackA_a23_result_2026-12-13.md`: a frozen bulk-RNA rule that sends primary GBM specimens to DNA testing first for whole-gene CDKN2A zero-copy loss PASSED once on CPTAC. It caught 29/30 losses and sent 37/62 specimens first.
2. `paper/trackA_tcga_transfer_result_2026-12-29.md`: the same frozen rule FAILED a one-time test on TCGA-GBM (STAR GENCODE v36 RNA, ASCAT3 SNP6 DNA). It caught 75/91 losses (recall 0.824) against a bar of 0.85, while the other pass marks were met.
3. `paper/trackA_tcga_miss_diagnosis_2026-12-30.md`: exploratory, post hoc diagnosis. The misses sit in TCGA's old Broad RNA-seq batch (19/32 found there vs 56/59 in the newer batch). The missed tumors are immune-rich, and the frozen model's immune term (M, negative coefficient) pushes them down. Leftover CDKN2A RNA from non-tumor cells is the suspected cause. Context-free rules (trio, locus_only, no_flank) and CNAPE held up.

**Spent, never use as a test again:** CPTAC PDC000204 and PDC000446, and TCGA-GBM for CDKN2A. Also spent are the cohorts listed in `paper/trackA_full_problem_audit_2026-12-11.md` §2C1. GLASS is parked (4 open gates, see `paper/trackA_glass_assay_protocol_2026-12-28.md`). Do not open GLASS molecular files.

## The task (no outcome data may be opened in this task)
**Question to prepare:** can a *purity-aware* RNA rule detect whole-gene CDKN2A zero-copy loss more robustly across sequencing batches? Such a rule models leftover CDKN2A expression as coming from non-tumor cells (estimated from immune and neural marker genes, or a deconvolution) instead of penalizing those markers.

Do these steps in order and stop at the first one that fails:

1. **Full prior-art search** on detecting homozygous deletions (or CDKN2A loss specifically) from bulk RNA, including purity, normal-contamination or deconvolution adjustment. Cover PubMed/PMC, bioRxiv/medRxiv, arXiv and GitHub. Start from CNAPE (PMID 31581092), RCANE (Commun Biol 2025), CNVkit/CopyKAT/inferCNV-on-bulk and any purity-adjusted expression method. Write `paper/trackA_purity_aware_prior_art_2026-12-30.md`. List each closest method, what it does, whether it is purity-aware, and whether code exists. Say plainly whether the idea is already published, and how the search was done. If it is already published as-is, stop and recommend either benchmarking that method or dropping the idea.
2. **Fresh data check, metadata only.** Find at least one untouched public GBM cohort with bulk RNA plus an independent DNA copy-number call for CDKN2A, from the same patient and ideally the same specimen, that needs nobody's reply. Check CGGA first (`cgga.org.cn`: WEseq_286, mRNAseq_325, mRNAseq_693). Find out whether CNV calls or only mutations are released, how many IDH-wildtype GBM patients have both RNA and WES, whether raw data are open (GSA PRJCA001636 may be controlled), the license, and any overlap with TCGA or CPTAC. Also look for other open sources (GEO series with RNA-seq plus panel/WES/array copy number). Read no expression or copy values. Count patients and expected class sizes. The minimum for a test is 50 evaluable patients with at least 15 per class (rule from `paper/trackA_a23_prereg_R_2026-12-12.md`). Write `paper/trackA_fresh_cdkn2a_data_2026-12-30.md`.
3. **Power and design draft** only if steps 1 and 2 pass. Draft a preregistration, `paper/trackA_purity_aware_prereg_DRAFT_2026-12-30.md`, with:
   - development on the spent cohorts only (CPTAC discovery, and the spent TCGA if useful, labelled as development);
   - the candidate method fully specified;
   - every applicable rival on the same data and score (frozen A23 constrained rule, CDKN2A alone, trio, genome-wide elastic net, CNAPE, RCANE, CNVkit, CopyKAT);
   - a format-free input if the fresh cohort is not GDC STAR v36 (for example within-sample ranks), justified;
   - the A23-R primary pass rule plus a superiority rule against the strongest rival;
   - a power calculation for the smallest gain that matters;
   - a single-use guard.
   Do not lock it and do not open fresh data. The user approves any lock and run.

## Notes
- Data hosts: GDC (`api.gdc.cancer.gov`) is open. Some hosts may be blocked in your sandbox, so record any block rather than working around it.
- Reusable code: `src/trackA_tcga_manifest.py` (metadata-only manifest pattern), `src/trackA_tcga_transfer.py` (single-use runner pattern), `src/trackA_a23_*.py` (frozen models, labels, metrics).
- Commit each step on `claude/project-thread-ci5bfo` with a plain message. Push.
- End with a 4-sentence plain summary for Vihan: the problem, what was done, the progress, and what's next.
