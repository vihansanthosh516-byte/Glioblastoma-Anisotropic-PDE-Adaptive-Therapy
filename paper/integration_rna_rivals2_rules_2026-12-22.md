# Integration: second test of our correction, robust version (rules locked before the run, 2026-12-22)

**SURVIVAL IS SIMULATED.** A pass is not evidence in real patients.

**Why a second test.** The first test (`paper/integration_rna_rivals_rules_2026-12-22.md`) FAILED rule 2: ours tied with standard corrections. That result stays a fail.
The method was then changed on practice seeds only, and is tested here on new seeds. This is the second try at this comparison.

**The change.** Each group's RNA bell curve gets a wide second part (weight 0.2, width 3 times the normal SD), so odd RNA values count less. The old version trusted
RNA too much and was biased low at strong effects. Nothing else changed. Code: `flex` with default settings in `src/integration_rna_headroom.py`.
Wide-tail (contaminated normal) models are a standard idea in robust statistics. No novelty is claimed for that part, and the combination has not been searched yet.

**Practice (40 worlds per cell each).** Seeds 8_870_000_000: 11.2% below latent-label EM (console only). Seeds 8_871_000_000: 12.5% (9.6 to 15.2),
`output/integration_rna_headroom_2026-12-22.json`. About 20 versions were tried; this one was the best single fit in both sets, so some of the gain may be luck. An oracle that knows the best possible
label odds is about 24% below latent-label EM, so that is near the limit for any method of this type.

**Test A.** Same 42 cells, rivals and error as the first test, seeds 8_880_000_000 on, 80 worlds per cell (VIBP and CNVassoc: first 10). Two extra rivals: the old version of ours,
and the average of the two latent-label EMs. **Test B.** Settings never used in practice: n 250 and 500, log HR 0.25, 0.75, 1.3, four new lab changes; seeds 8_890_000_000 on, 80 worlds per cell; no slow software.
One run each. A failed fit gets the worst error of that world.

**PASS needs all:**
1. A: at least 10% below VIBP and below CNVassoc, 95% intervals above 0;
2. A: below every simple rival, each 95% interval above 0, and (2b) at least 5% below the best one;
3. A: with true log HR 0, mean bias at most 0.10 in every cell;
4. A: never more than 10% worse than the best simple rival in any size-by-effect group;
5. B: below every simple rival, each 95% interval above 0.

**Limits known now.** The same 504 TCGA patients supply the RNA, labels and covariates in practice and in the test, so new seeds are not new patients. The true effect is assumed equal in both cohorts.
VIBP and CNVassoc are used outside their design (see the first rules file).

If this fails, no third version is tested on this design.

## Result (2026-12-22): FAIL overall. Test A passed all its rules; Test B failed rule 5. SIMULATED SURVIVAL ONLY
Outputs (local only): `output/integration_rna_rivals_gate2_2026-12-22.json`, `output/integration_rna_rivals2_unseen_2026-12-22.json`. Code unchanged since the lock (067e3c4); no failed fits.

**Test A (lab changes seen in practice, new seeds): rules 1 to 4 hold.** Ours 0.061.

| Rival | Mean error | Ours lower by (95% interval) |
|---|---|---|
| Average of the two EMs (best simple rival) | 0.067 | 9.2% (7.0 to 11.4) |
| Latent-label EM, raw RNA | 0.068 | 10.6% (8.6 to 12.8) |
| Latent-label EM, standardized RNA | 0.070 | 12.6% (10.4 to 14.8) |
| Regression calibration | 0.070 | 13.1% (11.2 to 14.9) |
| Our old version | 0.070 | 12.4% (10.7 to 14.2) |
| CNVassoc (10 worlds per cell) | 0.095 | 36.8% (31.0 to 42.1) |
| VIBP (10 worlds per cell) | 0.131 | 54.3% (49.3 to 58.3) |

Largest mean bias with no effect 0.018. In every size-by-effect group ours is below the best simple rival.

**Test B (lab changes, sizes and effects never used in practice): rule 5 fails.** Ours 0.082 is still the lowest, but latent-label EM on standardized RNA has 0.083:
1.7% (-1.5 to 4.6), a tie. Against the others: average of EMs 5.6% (2.6 to 8.4), regression calibration 14.3%, EM on raw RNA 20.1%, old version 21.9%.

- **Meaning.** The robust change is a real improvement over the old version in both tests. The lead over simple methods holds for lab changes like those in practice, but not against
  every simple method when the lab changes are larger and of a new kind. No claim that ours is better than standard methods in general.
- As locked: no third version is tested on this design. Same 504 patients throughout; survival is made up.
- Prior art for the robust version: three quick abstract-level searches only. Close pieces exist (outlier-robust joint survival models, e.g. arXiv 1912.05133; exposure misclassification that
  varies across studies, 10.1002/jrsm.1606). The exact combination was not seen, but novelty is unverified.
