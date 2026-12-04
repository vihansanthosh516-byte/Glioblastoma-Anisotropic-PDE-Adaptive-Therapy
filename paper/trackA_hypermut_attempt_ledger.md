# Track A hypermutation: attempt ledger

Every model tried on GLASS is listed here, pass or fail. GLASS is development data. Many tries on one small cohort (12 events) raise false-positive risk, so no GLASS result counts as positive without an untouched external cohort.

| # | Date | Attempt | Result | Source |
|---|---|---|---|---|
| 1 | 2026-12-04 | NEW (MMR+RAD18+MKI67+MYC-target+MGMT+cycles) vs MGMT, MGMT+cycles, CELLO2-features | NEW 0.754 vs MGMT 0.744; diff +0.009 (-0.104 to +0.120). No gain. | output/trackA_hypermut_dev_2026-12-04/metrics.json |
| 2 | 2026-12-04 | MGMT missingness / expression check | Signal is methylation: unmethylated 0/39 hypermutant, methylated 7/25, missing 5/33. Missing flag 0.453, expression 0.546 (both span 0.5). Methylation-only 0.820 on n=64, 7 events. Known biology, not new. | output/trackA_hypermut_mgmt_check_2026-12-04/ |
| 3 | 2026-12-04 | Within MGMT-methylated: MMR-proficiency x MKI67 + cycles | Failed. Subgroup n=46, 10 events. Score+cycles 0.468 (0.246-0.712); cycles 0.512; score alone 0.357 (sign not flipped; post hoc). Subgroup rule chosen after seeing count tables. | output/trackA_hypermut_within_mgmt_2026-12-04/ |
| - | 2026-12-04 | External cohort search (no modelling) | Best independent candidate CGGA paired subset (70 RNA pairs; WES 106 recurrent). MGMT/cycles unverified. CGGA team co-authored CELLO2, so CGGA likely in CELLO2 training. | scout report (not saved) |

Round 2 verdict: no positive. The GLASS hypermutation angle has 12 events and 4 tries; further GLASS tries add false-positive risk.
