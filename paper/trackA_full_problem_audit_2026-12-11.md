# Track A: full problem audit (2026-12-11)

How this was made: 5 independent read-only audits (early era to 11-22, middle era 11-23 to 12-05, region era 12-06 to 12-11, code + statistics, goals + process), plus my own spot checks of the code and outputs. Nothing was run or changed. Every number cites a file. Guesses are marked GUESS.

Scale of Track A today: 198 Track A files in `paper/` (of 416), 26 LOCKED preregs, 157 Track A commits, `START_HERE.md` = 207,765 bytes. About 14 distinct research questions in about 12 weeks. 0 of them met the project's own finish line.

---

## 0. The answer in one paragraph

**The core problem is that Track A has a finish line that the available data cannot reach, and no rule for stopping when it is not reached.** The rule says: invent a new, clearly unique method, beat every existing method on the same data, confirm it once on untouched human data under a frozen rule, and report honestly (`~/.claude/CLAUDE.md` "Uniqueness rule"; project `CLAUDE.md` "Track A reporting"). But (1) the questions chosen are ones where a simple known score already captures almost all the signal (Neftel MES axis 0.798 vs best fitted model 0.82, `paper/trackA_ceiling_result_2026-12-11.md`); (2) untouched public data with the right labels has 1 to 5 patients per set, too few to show a small gain; (3) every failure is answered with a new method variant on the same or next-found dataset, never with a stop. So every result, pass or fail, restarts the loop. That is the "circles".

Three smaller root causes feed it:
- **Method first, question second.** Methods were designed to be "new", then a dataset was found to test them. The biology question was never fixed first.
- **Data drives the plan.** Each newly found dataset became the next locked test (Petti, Sweden, Wu, Patel, GSE273274).
- **Prior art and power are checked after the work, not before.** Several tests could not pass even in principle, and several "new" ideas were found to be published only after the work.

---

## 1. Timeline: every question Track A tried

| # | Dates | Question | Data (n) | Result | Why it ended |
|---|---|---|---|---|---|
| 1 | to 10-20 | Old MSOS: cell state / zone classifier (C-GAT, attention) | multiomic-gbm | Patient-split: 0.638 vs cells-per-patient baseline 0.646 (`START_HERE.md`:212) | Leakage found. No gain. |
| 2 | 10-29 | Core vs edge programs: SenMayo, OXPHOS, TAM | Ivy+Angers 15, E-MTAB-8743 10 | Raw p 0.002-0.004. After adjustment p 0.37/0.67/0.44 (`paper/trackA_composition_finding.md`:13-15) | All null after confounds |
| 3 | 10-30 to 11-03 | scVI + donor adversary, HRA009021 | 10 donors | Never run: no sample-to-region map (`paper/trackA_v2_gate_report.md`:5) | Blocked |
| 4 | 10-31 to 11-01 | A5 sparse gene-gate classifier | Yu 2020, 6 donors | Won 4/6 donors, rule needed 5 (`paper/trackA_novelty_decision_20261101.md`:13) | Failed. Composition-only control nearly as good. |
| 5 | 11-07 to 11-12 | TMZ-response gene score | Yu 6, GBM-Space 12, HGCC 83 lines | HGCC rho -0.10 vs measured TMZ response (`paper/trackA_hgcc_tmz_102_result_2026-11-12.md`:11-13) | Score does not measure response |
| 6 | 11-10 | Myeloid-origin program | Yu, 5 donors | INCONCLUSIVE 3/5 (needed 4) | Low novelty |
| 7 | 11-13 to 11-17 | MP-RPV maximin gene-pair classifier | Artzi, 10 pairs | Picked no pairs; tied 0.50. Plain conditional logistic scored 1.00 (`paper/trackA_artzi_result_2026-11-17.md`) | Failed. Simple baselines saturate. |
| 8 | 11-17 to 11-23 | ~11 synthetic-only candidates (pooling, voting, probe, segmentation, crossover) | Simulated data | Each failed or tied plain logistic (`paper/trackA_adaptive_result.md`, `trackA_segmentation_result.md`) | Truth defined by own simulator |
| 9 | 11-23 | TMZ dev2-dev6 methods | Simulated | dev4 "9/9 pass" with post hoc gate; dev5 lost 6/7 to an established method (`paper/trackA_dev5_tmz_result_2026-11-23.md`:17-24) | Retired |
| 10 | 11-24 | TMZ repair-axis score | Mayo PDX 27, then GSE7696 68 | Mayo rho 0.367 p 0.040; GSE7696 wrong direction p 0.94 (`paper/trackA_tmz_gse7696_result_2026-11-24.md`:7-14) | Failed on humans |
| 11 | 11-24 | Region: one-section transfer, AT15 adaptive confidence | GBM-Space 3 donors, then 1 | Needed 4 donors, got 3; AT15 0.809 vs 0.90 needed (`paper/trackA_region_at15_result_2026-11-24.md`:9-22) | Dev gain was overfit |
| 12 | 12-04 | Hypermutation risk, TMZ duration, survival | GLASS 97 pairs, 11-12 events | 0.754 vs MGMT 0.744; prior art (Mu 2023) already covers it (`paper/trackA_hypermut_attempt_ledger.md`:7-13) | Not new. Not testable. Paused. |
| 13 | 12-05 to 12-10 | Is core/edge signal just tumor purity? Then tumor cells only | 14 locked tests on Gill, Ivy, Hu, GSE116520, Greenwald, Pai, Darmanis, Sweden, GBmap, Wu2025 | Direction robust (15/17 patients, post hoc), size varies 0.43-0.99 (`paper/trackA_region_synthesis_2026-12-10.md`) | Already published (Ravi 2022, Mossi 2026, de Jong 2026) |
| 14 | 12-10 to 12-11 | Beat Neftel: position model, v2 ideas, MERIT (non-tumor cells), ceiling | 16 patients LOCO; fresh Patel 3, GSE273274 1, Petti 3 | LOCO 0.818 vs 0.798 p 0.28; Patel 0.636 vs 0.638; MERIT fresh 2/4; Petti only clean pair Neftel wins (`output/trackA_microenv/fresh_petti.json`) | No win |

Pattern: 14 questions, 11 pivots, about 1 new question per week, and the last 3 weeks were one question attacked with about 22 locked runs.

---

## 2. Every problem found

Severity: **C** = critical (changes conclusions or blocks the project), **H** = high, **M** = medium, **L** = low.

### A. The goal and the rules

A1 (C). **The finish line cannot be reached with this data.** It needs a new method + beats all baselines + confirmed once on untouched data + honest. Untouched labelled data is 1-5 patients per set. Each try spends a set. Result: no honest end state exists. Evidence: synthesis "A new method that beats existing ones: NOT met" (`paper/trackA_region_synthesis_2026-12-10.md`).

A2 (C). **No stopping rule, no budget, no end date.** "Keep working after a failed test" (`START_HERE.md`), "Until it is unique, do not stop" (global `CLAUDE.md`), "never stop at one dataset" (memory `keep-searching-data`). No document says when Track A is closed.

A3 (C). **The rule rewards inventing methods, but the data show methods are not the limit.** In Artzi, plain conditional logistic got 1.00 (#7). In region work, the unfitted Neftel score is within 0.02 of any fitted model (#14). The limit is data, not method. A "new method" race on a saturated question cannot be won.

A4 (H). **"New biology" vs what was tested.** The user rule says no confirmatory work (memory `new-biology-not-confirmatory`). The last 3 weeks mostly replicated a published gradient (Mossi 2026, de Jong 2026, Ravi 2022; `paper/trackA_prior_art_tumorcell_gradient_2026-12-10.md`).

A5 (H). **Honest negatives are not allowed to be an ending.** The 12-10 synthesis already lists a complete honest result (direction replicates, bulk signal is mostly purity, purity model transfers, nothing beats Neftel). It is not accepted as "done" only because of A1.

A6 (M). **Rules contradicted each other over time.** "Do not contact authors" (`paper/trackA_v2_gate_report.md`:17,51) then "data-access requests are allowed" (`START_HERE.md`:37). The blocker from weeks 3-5 was self-imposed.

A7 (M). **Scope and deadline are unclear.** `CLAUDE.md` says personal research, not ISEF/GARSEF; memory says GARE Feb 2027. No document says what Track A must deliver, by when, or what "good enough" looks like. Track A competes with Tracks B and C for the same person.

### B. The question

B1 (C). **The question kept changing** (14 questions, table above). Nothing was finished before the next started. Two recovery plans said "keep the question fixed" (`paper/trackA_recovery_plan.md`:3) and it still moved.

B2 (C). **When the question finally stayed fixed (core vs edge), it was already answered.** Predicting where a biopsy came from is solved by MRI in the clinic, and the expression gradient is published. So it is neither a clinical need nor new biology. GUESS: this is why every win is tiny.

B3 (H). **Questions were chosen from data availability, not biology.** Each new dataset became a new test. The dataset-search files are about as many as the result files.

B4 (H). **Prior art checked after the work.** Hypermutation: Mu 2023 found after the feasibility gate and counts (#12). Region gradient: prior art found after 14 tests (#13). The 12-04 shortlist says no full prior-art search was done for any item.

B5 (M). **The research-plan question and the tested question diverge.** The Rockney brief (12-05) asks "how much of core/edge biology is purity?" The tests after 12-10 ask "can we beat Neftel?"

### C. The data

C1 (C). **There is almost no untouched, labelled, multi-patient region data in public.** Spent: Yu, HGCC, Artzi, Ivy, Angers, Gill, Hu, GSE116520, Greenwald, Pai, Darmanis, Sweden, GBmap, Wu2025, GBM-Space, Mayo, GSE7696, GLASS, GSE273274, Patel 2024, Petti scRNA, Stanford multiomic-gbm (used by old scripts `src/01_load_and_filter.py`:101-108). Only lead: Purzner 2026 (5 patients, 32 biopsies), GEO withheld (`paper/trackA_new_data_search_2026-12-11.md`).

C2 (C). **Fresh tests are too small to decide anything.** GSE273274: 1 eligible patient. Patel: 3. Petti: 3, with 1 clean. At n=3 the best sign-test p is 0.125, and "MERIT > 0.5 in all 3" happens by chance 1 time in 8.

C3 (H). **Spent data reused under new questions.** Pai used 3 times (bulk, tumor-cell, MERIT training). Greenwald twice. The same 16 patients used for position LOCO, v2, ceiling and MERIT development.

C4 (H). **Data that could never answer the question was scoped for weeks.** HRA009021 (765 GB, no region map), GBM-Space (no nucleus-to-region map), SNUH (donor overlap). There are more than a dozen documents on these, and nothing usable came out.

C5 (H). **Waiting on people as a blocker with no fallback date.** GBM-Space, Nam 2023 (draft never sent), Harwood, Larroquette, Rockne brief (no reply on file), Purzner (not yet asked).

C6 (M). **Platform mix.** Smart-seq (Darmanis), 10x whole cell, snRNA (Patel, recurrent tumors), Visium spots (Greenwald), arrays (GSE116520), all pooled or compared.

### D. The labels ("core" and "edge" are not one thing)

D1 (C). **"Core vs edge" means different things in each dataset**:
- MRI enhancing vs non-enhancing: Gill, Hu, Wu2025, Patel.
- Pathologist microdissection: Ivy.
- Surgical site: Petti, Darmanis.
- 5-ALA fluorescence zones: Sweden.
- Surgeon navigation: Greenwald.
- "Tumour vs surrounding": GSE273274.
- Unpaired: GSE116520.

Wu2025 shows the signal is mostly "inside vs outside the enhancing mass" (0.80-0.90). Core vs rim inside the tumor is only 0.53-0.65. Pooled models learn "inside vs outside", not "core vs edge".

D2 (H). **Region label is tangled with tumor purity.** Edge samples have fewer tumor cells, so any tumor-content signal predicts region. In bulk, the "beyond purity" effect is biggest where purity is measured worst (GSE116520 purity AUROC 0.61 → 0.80 after; Pai 1.00 → 0.56; Hu with DNA purity 0.66). This fits leftover confounding (`paper/trackA_region_synthesis_2026-12-10.md`).

D3 (H). **Circular labels in GBM-Space.** "Core" is defined as at least 50% cellular-tumor area, so "density explains core" (AUROC 0.91-0.93) is partly true by definition.

D4 (H). **Malignant labels differ by cohort.** The author labels are used for Darmanis, Sweden and GBmap. The project's own CNV rule is used for Pai, Wu and all the fresh sets. So "tumor cell" means something different in each cohort.

D5 (M). The 50-gene "hypoxia/MES" program was first built as a tumor-density proxy. It was anti-correlated with true purity in TCGA (rho -0.17). Then it was renamed (`paper/trackA_tcga_purity_result_2026-12-06.md`).

### E. Code bugs and method flaws (current region code)

E1 (C). **The tumor-cell (CNV) caller has no normal reference and fails silently.** `src/trackA_position_data.py`:50-63:
- It z-scores chr7 minus chr10 within the sample and fits 2 Gaussians.
- If the 2 means differ by less than 0.1, it returns 0 tumor cells.

Result: 0 malignant cells in GSE273274 R1/R3, Petti WU-1226 and GBM034. That is 4 of 6 fresh patients. Other weaknesses:
- It was never checked against author labels, although GBmap and Sweden have them.
- It uses only chr7 and chr10.
- It uses an old Illumina chromosome map.

E2 (C). **MERIT's "non-tumor" cells contain tumor cells.** Non-tumor is "everything the CNV rule did not call". When the rule calls 0, every cell counts as non-tumor. So the Petti "replicates = true" rests on 2 of 3 contaminated pairs (`output/trackA_microenv/fresh_petti.json`). The MERIT dev numbers on Pai and Wu (0.835) are likely inflated the same way. The "other" cell type has composition weight +0.905, core-high, so it partly measures tumor burden.

E3 (C). **Batch, ambient RNA and dissociation are not controlled.** Core and edge are almost always separate libraries, so any library difference separates them. There is no correction for ambient RNA, mito %, doublets or depth, and the UMI floor is only 500.
- The genes the model learns look like contamination: PLP1, MBP and SYT1 at the edge; SPP1, FTL, EEF1A1 and MT2A in the core.
- Within-patient CV reaches 0.96, and still 0.93 after Neftel is removed. Cross-cohort LOCO drops to 0.605 (`output/trackA_ceiling/result.json`). So most of the within-patient signal is library structure.
- In Sweden, core cells have 1.6-2.2x more UMIs, and the score correlates with UMI count (rho 0.41).

E4 (H). **The model's main setting is stuck at the edge of its range.** All folds chose C = 0.001, the smallest value in the grid (`output/trackA_position/result.json`; grid `src/trackA_position_loco.py`:16). The best value is probably outside the grid. Sample weights also rescale the effective C between folds.

E5 (H). **The gene filter does nothing.** The `DET` test compares per-patient z-scores to the global minimum. It keeps 13,383 of 13,383 genes (`output/trackA_position/result.json`). tumorcell_v2 idea D's "top-2000 detected genes" is therefore close to arbitrary.

E6 (H). **The Neftel comparator is a simple copy, not the published method.**
- It is a mean of MES genes minus NPC+OPC genes.
- The published method uses expression-matched control genes and a 2D state plane. That is not built.
- The gene list is a third-party copy (AC has 37-39 genes; UNVERIFIED vs the paper supplement).
- In GSE273274 R2, Neftel scores 0.236 (inverted). That one patient makes the model look better.

E7 (M). Holm correction in `src/trackA_tumorcell_v2.py`:229 does not take the running maximum. It is slightly too lenient.

E8 (M). Fixed seed 20261211 is used everywhere, with no repeat subsampling.

E9 (M). The Wu letter-to-label map is hard-coded twice (`trackA_position_data.py`, `trackA_microenv_data.py`). If they drift apart, nothing warns. Pai uses only P1, P4 and P6, and the rule for this choice is not documented.

E10 (M). Patel in `trackA_microenv_fresh.py` skips the 500-UMI filter and gene de-duplication that training used.

E11 (L). Sweden counts are read from `X` but GBmap from `raw/X`. If Sweden `X` is not raw counts, normalization is wrong. UNVERIFIED.

### F. Statistics

F1 (C). **Pseudoreplication.** AUROC and permutation p-values are computed over cells, but the true replicate is the library (1 core sample vs 1 edge sample). So p = 0.0001 values (Darmanis, Pai, Greenwald tumor-cell tests) measure "these 2 libraries differ", not "regions differ".

F2 (C). **Many tests could not pass by design.**
- Region transfer: the best possible p with 4 donors is 0.0625.
- Artzi needed 10 pairs to reach p < 0.05.
- Petti Visium spot AUROC bar was impossible because of per-section z-scoring.
- Gill H2 failed only because Saadawy started at 0.48.
- Sweden prereg counted C(6,4) as 15, but the correct value is 35.

F3 (C). **Power to detect the gain we actually see is about 10%.** A mean gain of 0.02 with patient SD about 0.09 at n=16 has power near 10%. "NO WIN" means "no evidence", not "no effect", and more of the same cannot change that.

F4 (H). **No correction across about 26 locked tests.** Each lock protects one test, but the chain of tests on overlapping data is a garden of forking paths.

F5 (H). **Post hoc pooled headline.** "15/17 patients, sign test p 0.0012" is post hoc. It includes cohorts that failed their own bars and patients with 2-3 cells. The synthesis text says 12/13 while its table says 15/17.

F6 (H). **Unbalanced cell counts.** Examples: Darmanis BT_S2 502 vs 29 cells; Wu 6514 12,484 vs 71; Sweden SL040 33,311 vs 1,210. Patients with under 30 cells on one side have AUROC error of about 0.05 or more, but count equally.

F7 (H). **Eligibility rule biases the sample.** Patients need at least 20 tumor cells per side. Only 16 of 29 patients pass, and 10 GBmap patients are dropped. The edge tumor cells kept are an extreme tail of the CNV score.

F8 (M). The "best benchmark" is picked by mean AUC on the test patients. This favors the baseline, which makes "no win" conservative.

F9 (M). Mayo "PASS" (p = 0.040, n = 27) was noise-level. The random-swap 95th percentile was 0.322 vs 0.367. MGMT-group ratios were seen before the lock, and the endpoint was switched from in vitro to in vivo the same day.

### G. Process

G1 (C). **Every failure starts a new variant, never a stop.** The region chain was density proxy, then purity adjustment, then tumor cells only, then position model, then v2 ideas, then MERIT, then MERIT on Petti.

G2 (H). **Development on spent or simulated data.**
- About 17 synthetic rounds, each scored against truth defined by its own simulator.
- AT15: a dev gain of 0.903 collapsed to 0.809 on fresh data.
- The 50-gene program was developed on the same 15 sections it was then tested on.

G3 (H). **Locked rules not carried forward.** The test #1 rule "exploratory if the CNV rule calls fewer than 20 tumor cells per side" was dropped from the Petti prereg. I wrote that prereg, so this was my mistake (`paper/trackA_microenv_petti_result_2026-12-11.md`).

G4 (H). **Weak comparators first, strong ones later, so progress claims reversed.** dev4 "9/9" collapsed in dev5. PASTE2, Zhao 2019 and CELLO2 were never run.

G5 (M). **Document sprawl.** 198 Track A files. `START_HERE.md` is 207 KB, about 52k tokens, so "read it first" is not practical for a new session or for Codex. Track A names 2 different things: old MSOS scripts 01-41 and the current region work.

G6 (M). **Claude/Codex handoffs.** Each switch re-reads a huge status file. `decisions.md` has only a few Track A lines against 157 commits.

G7 (M). **Process overhead in place of science.** On 11-23, lock machinery (24 tests), claim charts and boxes were built before any real-data question was settled.

G8 (L). **Counts disagree between files.**
- Mayo had 29 vs 27 models.
- GSE7696 had 52/28 vs 42/26 patients.
- The Rockney brief says "32 sections from 6 patients", but only 3+1 were usable.

G9 (L). An HGCC data-exposure incident during a browser preview (`START_HERE.md`:33).

### H. Reporting

H1 (H). The "Rockney brief" leaves out the failed TMZ and hypermutation lines. This is fine for a pitch, but it does not show the full record.

H2 (M). Some titles were later corrected for overclaiming, for example "both shifts vanish" and "explained by" (`paper/trackA_null_result.md`:5, `trackA_composition_finding.md`:41-43). The habit is real, even though it was caught.

H3 (M). Novelty checks were mostly abstracts-only, run by a single agent. MERIT novelty is "unverified".

---

## 3. What Track A has honestly shown (this is real, and it is not nothing)

1. **Inside tumor cells, a hypoxia/MES program is higher in the core than the edge.** This held in 15 of 17 eligible patients across 6 datasets (post hoc), with effect sizes from 0.43 to 0.99. It replicates published work; it is not new.
2. **In bulk tissue, most of the core-vs-edge signal is tumor purity.** The part "beyond purity" is moderate and partly leftover confounding.
3. **A DNA-anchored RNA purity model transfers across platforms** (rho 0.68 vs WES purity in Hu 2023).
4. **No tested method beats the published Neftel axis on tumor cells.** The ceiling analysis says at most about +0.02 is available.
5. **Many published "edge" signatures track tumor density, not position.**
6. **Methods record:** about 26 locked preregs with negatives kept. That is unusually disciplined. The problem is not dishonesty. The problem is the target.

---

## 4. Is "core vs edge, beat Neftel" winnable? No, not as posed.

- The label means "inside vs outside the tumor mass" more than "core vs edge" (D1).
- The baseline already captures the biology (A3, E6). The remaining signal after Neftel is 0.61-0.66 across cohorts.
- To show a +0.02 gain at 80% power would need many more patients than exist in public (F3). GUESS: on the order of 100+ patients.
- Within-patient separability is mostly library batch (E3), so bigger within-patient models will not transfer.
- Fresh public data is used up (C1).

---

## 5. How to break the loop (decisions for the user)

These need the user's choice. Nothing below has been done.

1. **Define "done" in writing, with a date.** For example: "Track A is done when the honest region result (section 3) is written up as a short paper or poster, by <date>." Treat a strong negative or characterization result as a valid ending.
2. **Change or scope the uniqueness rule for Track A.** Either (a) keep it, but only for a NEW question chosen with the gates below, or (b) allow a "rigorous characterization" result (for example, "core/edge signatures are mostly purity and batch; here is a corrected benchmark") to count.
3. **If a new question is chosen, use 4 gates BEFORE opening any data:**
   - a. Full prior-art check.
   - b. A dataset with at least 10 independent patients and labels that mean one thing.
   - c. Simple baselines first, then ask whether a gap can exist at all.
   - d. A power calculation for the smallest gain that would matter.
4. **Hard caps:** no more locked tests with n of 4 or less; freeze the 16-patient cache as spent; a maximum number of tries per question, then stop.
5. **Fix the core tools before any reuse:**
   - a reference-based tumor-cell caller (inferCNV or Numbat), checked against author labels;
   - sample-level statistics in place of cell-level;
   - ambient, mito and depth covariates.
6. **Shrink the paperwork:** a 1-page Track A status file in place of the 207 KB `START_HERE.md` section; archive the rest.
7. **Data:** the only good new lead is Purzner 2026. Asking costs one email. Do not block on it.
