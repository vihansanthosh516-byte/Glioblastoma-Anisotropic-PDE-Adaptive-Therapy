# Track A hypermutation: attempt ledger

Every model tried on GLASS is listed here, pass or fail. GLASS is development data. Many tries on one small cohort (12 events) raise false-positive risk, so no GLASS result counts as positive without an untouched external cohort.

| # | Date | Attempt | Result | Source |
|---|---|---|---|---|
| 1 | 2026-12-04 | NEW (MMR+RAD18+MKI67+MYC-target+MGMT+cycles) vs MGMT, MGMT+cycles, CELLO2-features | NEW 0.754 vs MGMT 0.744; diff +0.009 (-0.104 to +0.120). No gain. | output/trackA_hypermut_dev_2026-12-04/metrics.json |
| 2 | 2026-12-04 | MGMT missingness / expression check | Signal is methylation: unmethylated 0/39 hypermutant, methylated 7/25, missing 5/33. Missing flag 0.453, expression 0.546 (both span 0.5). Methylation-only 0.820 on n=64, 7 events. Known biology, not new. | output/trackA_hypermut_mgmt_check_2026-12-04/ |
| 3 | 2026-12-04 | Within MGMT-methylated: MMR-proficiency x MKI67 + cycles | Failed. Subgroup n=46, 10 events. Score+cycles 0.468 (0.246-0.712); cycles 0.512; score alone 0.357 (sign not flipped; post hoc). Subgroup rule chosen after seeing count tables. | output/trackA_hypermut_within_mgmt_2026-12-04/ |
| - | 2026-12-04 | External cohort search (no modelling) | Best independent candidate CGGA paired subset (70 RNA pairs; WES 106 recurrent). MGMT/cycles unverified. CGGA team co-authored CELLO2, so CGGA likely in CELLO2 training. | scout report (not saved) |

| 5 | 2026-12-04 | New endpoint: post-recurrence survival; recurrence proliferation (Hallmark G2M) + primary-to-recurrence delta vs clinical (age, MGMT, hypermutation) | Failed. n=59, 56 deaths. C-index C0 0.564, C1 0.553, NEW 0.568; NEW-C1 +0.012 (-0.028 to +0.065). All near chance. | output/trackA_prs_prolif_delta_2026-12-04/ |
| - | 2026-12-04 | CGGA web check | No stated primary-recurrent pairing; download page HTTP 500; MGMT/TMZ cycles unverified; CGGA likely in CELLO2. Weak for hypermutation validation. | scout report |

| - | 2026-12-04 | CGGA download + counts (idea 1 feasibility: score x chemo on OS) | Downloaded from cgga-cns.org.cn (6 files, ~44 MB, data/external/cgga, git-ignored). Clinical has no MGMT column and no TMZ cycles; chemo is yes/no. Primary IDH-wt grade IV with OS+chemo known: 693 batch 100 (86 deaths; chemo 88 yes / 12 no), 325 batch 71 (61 deaths; 49 / 22). Only 34 untreated, not randomised. Idea 1 not run: too few controls, no MGMT, strong selection bias. | scripts/trackA/cgga_count.py |

Round 2 verdict: no positive. The GLASS hypermutation angle has 12 events and 4 tries; further GLASS tries add false-positive risk.

## Status 2026-12-04

Track A paused by user decision. Resume after the HPC Track C results, choosing a Track A question that fits what Track C needs. No GLASS or CGGA test is open.
