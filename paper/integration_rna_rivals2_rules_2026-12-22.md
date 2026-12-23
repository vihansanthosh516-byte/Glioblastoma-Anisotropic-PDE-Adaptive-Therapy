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
