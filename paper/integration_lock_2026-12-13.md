# Integration lock (light pre-registration, author use only)

Written 2026-12-15. Plan: `paper/integration_plan_loop5_2026-12-14.md`.

**This integration is NOT blind to Track B or Track C.** Both tracks had been run, and their results were known to the author, the coordinator and the build agent, before this lock was written. This lock fixes the code, inputs, seed and repetitions from here on. It does not make the integration confirmatory. Every output is exploratory.

REGISTRATION_URL: https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/releases/tag/integration-prereg-light-2026-12-16
PREREG_TYPE: light (git tag, author use only)
GIT_TAG: integration-prereg-light-2026-12-16
B2_TRANSPORT_RULE: trackB_loop5_section9

When this file was written, the tag did not exist yet. The URL is valid only once the commit holding this file is tagged and pushed. The guard refuses `--real` until the local tag exists and contains exactly this file. It does not check GitHub.

## What was known before this lock
- Track B: B1 12/27; B2 17/57, CI 0.184-0.434, section 9 row f; B2 by MGMT. B2 is also "exposed" in Track B's own lock.
- Track C: OS HR 1.02 (0.67-1.48); PFI HR 1.16 (0.76-1.70); C0 tables; covariate structure.
- Track A: locked counts 29 / 1 / 24 / 8. All published HRs.
- The loop-5 plan, its gates, B2 rule, priors and estimator were written and committed (`ce379a8`) before the Track B run (`4176962`) and the Track C run (`89042b3`).
- The real-mode grid code and the export converter were written **after** those results were known (deviation 4).

## Manifest
`sha256lf` is the hash after converting CRLF to LF. `sha256` is the hash of the raw bytes. The guard checks every line.

- sha256lf: e91aed37b7797935a5af3b841f8296e904a0ca2710902dbc6483380f08deffd8  paper/integration_plan_loop4_2026-12-13.md
- sha256lf: adf047c21384704a6b34c8029d36e1cc0824407534ee00a55387386a2bd4119c  paper/integration_plan_loop5_2026-12-14.md
- sha256lf: 30325fd04e848ad3a41aee3d2b0b2ba3c25b6600c79cd6acd351dfe8363f4144  src/integration_qba_core.py
- sha256lf: e5b221e12bd4962b4199152c5b66da71ecd1aa59cf2e9a0856a24c8ed23d1bf6  src/integration_qba_sim.py
- sha256lf: 0925a8831d0c2cfd469bf6f61a26586373b17bef756bfd4bda84674f73176984  src/integration_qba_correct.py
- sha256lf: dbeabb4882870d91bf6c3dab110a66add4e3802ea6aaa807ff4788e8c150db67  src/integration_qba_io.py
- sha256lf: 7943b2380e145cf2a655d042d0343dbef3e47810e4248017360df2a969c1dea1  src/integration_qba_pipeline.py
- sha256lf: 54811c295a1394e110bcfcd1dcb007318f23a7661b6f4d7a8161b7fc40a4dc75  src/integration_qba_export_tracks.py
- sha256lf: 807adc7793a053862d1ef8da5c56449a884c4300c06d0d5aab2a996d65e33af4  tests/test_integration_qba_core.py
- sha256lf: be2b52c8729c77e326a96f9bdfec2efdbefaf7f85e7bb8ec195a8dba21324edc  tests/test_integration_qba_gates.py
- sha256lf: 203d234de683d85d12eae7abfc0841c22826e75c6a56584c4b591ac5659a9729  tests/test_integration_qba_io.py
- sha256lf: a6632f173fe0a892ae4ac890dd88d164117573dc4dee7a88fa2224ec0746e2c4  tests/test_integration_qba_real.py
- sha256lf: 16992e00a4dc8be4af86cfc9ce60fb55c296f10d2b24d74e1914c3770501a14e  paper/trackB_plan_loop5_2026-12-14.md
- sha256lf: 550837260e74970bb9e33f2b93fb5b38871f35f473cee1f6ca5b6dd010aa8a36  paper/trackB_lock_2026-12-13.md
- sha256lf: bdb77f10b62ca28534e331ded199b6f19ccf4fcad931c0e4edd2c22468c5b473  paper/trackC_plan_loop4_2026-12-13.md
- sha256lf: 38d7cc61db0e492541498f353f313457fc41318f059fe78b1690ca9b6beb0252  paper/trackC_lock_2026-12-13.md
- sha256: 3065ac5e42abed6dcfa3217cc466d2ebe2ce8a73d29511a53f27e2b79027b836  output/trackB_integration_inputs.json
- sha256: 29805ff92f2c35bb127006bc3ba6048a72f1b2949d9ea07fb8e159ddf3b20802  output/trackC_integration_inputs.json
- sha256: fb86e710fc40dcdc5beb743e31a575858eb81ff00337a7ce5e78e8d9c7704b43  output/trackB_audit_result_2026-12-13.json
- sha256: c8fa856ae0ea1f70c96388284cb1f9eab129517f68eae646a220ac1cc1104431  output/trackC_prelock_counts_2026-12-15.json
- sha256: dc3aafff1a3e382f42f4782ec561059c1a33718e072c391fdd7408235ac33741  output/trackC_covariates_for_integration_2026-12-15.json
- sha256: 6486fd32c81e169b72a794926df7a895c81559b03712c2357465a8cf7f8accb7  output/trackC_postlock_loop4/results.json
- sha256: dd5fb43bc2da5dc98ff4d09672930701287ff1db1abbc93939ad88d06eaa47b7  output/integration_qba_synthetic_loop5_2026-12-14.json
- sha256: a98a39a1ae5e3a826e98122bbaf1253723f23808043f32ce62828f375f637f74  C:\Users\vihan\.codex\worktrees\a23\science\output\trackA_handoff_2026-12-13.json

The Track A hash was supplied by the coordinator. The build agent did not open that file; the guard recomputes the hash at run time.

## What `--real` runs (seed 20261213, 1000 repetitions, fixed in the code)
1. Closed-form Q3 table and enrolment table (no track data).
2. Transport: DerSimonian-Laird with B2 as the 4th row, because row f joins.
3. C0 lower bounds on label error (d/2). These are not accuracies.
4. Q1 forward grid with Track C's covariate structure. It adds transport p_FP quantiles at each tau, three onset scenarios, and the MGMT-route scenario.
5. ADEMP, 49 mechanisms, known bias parameters, with Track C's covariate structure.
6. Q3 simulation: 56 cells at 3 event levels, known bias parameters.

**Skipped:**
- **Q2:** not run, per plan 6.5. The registered gates failed on synthetic data, and no published row has its events and adjustment set extracted.
- **PBA versions of ADEMP and Q3:** about 104 and 583 CPU-hours. Q3 is therefore not marginal over the priors, as plan 6.3 defines it, and has no 10th/90th prior-quantile version.
- **B2 as a direct p_FP scenario:** no published PFS row passes the frozen row-matching rule, because its criteria fields were never extracted.
- **Track C hazard ratios:** the plan gives them no role, so they are neither read nor corrected.

## Validation status (synthetic data, 1000 repetitions, 23 correctly specified mechanisms)
- **Bias gate (D7): FAILED.** 21/23 within 2 MCSE and no Holm rejection, but Se/Sp 0.81/0.68 at 110 events has bias +0.52 (MCSE 1.31).
- **Coverage gate: FAILED.** 21/23 within 95% ± 2% (0.921 at Se/Sp 0.81/0.68; 0.973 at one Q3 corner).
- Before the bias-reduction remedy, 16/23 were within 2 MCSE.
- Conditions near Se/Sp 0.81/0.68 with about 110 events are outside validated conditions and must be flagged.
- In the synthetic Q3 subset, all 8 non-differential and adjusted cells were within ±10% of the closed form. This corrects the draft lock, which said 7 of 8.

## Deviations
1. **Registration:** a git tag replaces OSF. This is weaker: the author controls the repository and can delete or recreate a tag.
2. **Not blind:** Track B and C results were known before this lock.
3. **D1:** the simulator code was written before any lock.
4. **Real-mode grids added late:** until 2026-12-15, `--real` returned only tables and did not run the plan's Q1, ADEMP and Q3 grids. They were added after B and C were known. They follow plan sections 5.1, 5.3, 5.5, 6.1, 6.2 and 6.5. No gate, estimator, accuracy grid or prior was changed. They were tested on fabricated inputs only.
5. **Guard changes:** text hashes are LF-normalised, because a git checkout had changed the line endings and the draft's raw hashes no longer matched. Content was verified as identical. The git-tag check is new.
6. **D2:** events 250 runs at n = 370. **D4:** the last onset bin is 26-52 weeks.
7. **D3:** B2 joins transport unless its CI lower bound is above 0.40.
8. **D6:** the estimator is the one-step bias-reduced MLE. **D7:** Holm rule for the bias gate.
9. **D11:** the Jeffreys priors from Track A apply to RNA labels only. This run reports them but does not use them, because the PBA is skipped.
10. **Known parameters replace PBA** in ADEMP and Q3 (see Skipped).

## Assumptions that are not measurements
- p_FP: B2 and the published shares are per flagged patient or first suspicious visit. The simulator uses a per-patient probability.
- Burdenko MGMT "positive" is read as methylated. No data dictionary was obtained.
- The MGMT route assumes pseudoprogression is independent of CDKN2A given MGMT.
- Covariate effects on hazard (age, MGMT, KPS), the 30-week baseline median, the 15% death share and the 52-week differential-error horizon are assumed, not taken from any track.
- The base prevalence stays at the plan's 0.57. Track C observed 80/143 = 0.559.
