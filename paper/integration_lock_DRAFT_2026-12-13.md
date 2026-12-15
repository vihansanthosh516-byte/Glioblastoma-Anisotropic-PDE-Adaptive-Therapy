# Integration lock — DRAFT (plan: integration_plan_loop5_2026-12-14.md; updated 2026-12-14)

**Status: DRAFT. Not a lock.** The guard in `src/integration_qba_io.py` reads only
`paper/integration_lock_2026-12-13.md`. This file has a different name and a placeholder URL, so
the real analysis stays refused. All numbers come from **simulated (SYNTHETIC) data**. No track
result and no outcome value was read.

```
REGISTRATION_URL: <PENDING - user must register the loop-5 plan on OSF and paste the URL here>
B2_TRANSPORT_RULE: trackB_loop5_section9
```

## 1. Manifest (SHA-256, computed 2026-12-14 after the loop-5 re-run)

- sha256: adf047c21384704a6b34c8029d36e1cc0824407534ee00a55387386a2bd4119c  paper/integration_plan_loop5_2026-12-14.md
- sha256: 71489ac4dfdaa2ea75ab9b9c8e2f67ad044f0a58cd1402606007815401981a5f  paper/integration_plan_loop4_2026-12-13.md
- sha256: 30325fd04e848ad3a41aee3d2b0b2ba3c25b6600c79cd6acd351dfe8363f4144  src/integration_qba_core.py
- sha256: e5b221e12bd4962b4199152c5b66da71ecd1aa59cf2e9a0856a24c8ed23d1bf6  src/integration_qba_sim.py
- sha256: 0925a8831d0c2cfd469bf6f61a26586373b17bef756bfd4bda84674f73176984  src/integration_qba_correct.py
- sha256: 0389658211379839e3743fa80b3f632a713acac59fcc46c7d14050a7339aa863  src/integration_qba_io.py
- sha256: 5a9dd770be46fc21984d08463f1cd142745b910c21bac9bc1c813e7fb1970452  src/integration_qba_pipeline.py
- sha256: a1ab2bf1deba585d47524ddf51a6006b17377852687c9bf3b8327ff01d71a519  tests/test_integration_qba_core.py
- sha256: 67a85754b99030d20dd72f981a5ce29431d341fecdeb329bd5e5b6df9754cf1c  tests/test_integration_qba_gates.py
- sha256: e28c850134860312a5ef322e5b1572bda15cbec01d081e41b5874e340cb59033  tests/test_integration_qba_io.py
- sha256: a98a39a1ae5e3a826e98122bbaf1253723f23808043f32ce62828f375f637f74  C:\Users\vihan\.codex\worktrees\a23\science\output\trackA_handoff_2026-12-13.json

The Track A hash was supplied by the coordinator (0b-D8). It was not recomputed in this session,
because reading that file was refused by the permission system. The guard recomputes it at real-run time.

Context hashes (not in the guard manifest): synthetic run v1 (loop 4, MLE)
`output/integration_qba_synthetic_2026-12-14.json` f5bb202d…f3dd; loop-5 re-run
`output/integration_qba_synthetic_loop5_2026-12-14.json` dd5fb43b…47b7.
Plan hash at re-run start (2026-12-14T23:23:05-06:00): adf047c2…119c, the same as the manifest.

Regenerate with `.venv\Scripts\python.exe -W ignore src\integration_qba_pipeline.py --manifest`.

## 2. Pre-lock decisions applied (plan loop 5, section 0b)

| Item | What the code does now |
|---|---|
| D1, D2, D4 | logged deviations (code before lock; events 250 at n = 370; onset bin 26-52 w) |
| D3 | B2 joins transport unless its Clopper-Pearson lower bound > 0.40 (Track B row a). The Track B file must carry `b2_decision_row` a-f; the validator refuses if row a does not match lower bound > 0.40 |
| D6 | registered estimator = one-step bias-reduced MLE (Kosmidis-Firth adjustment with per-patient P, Q); SE from observed information at the MLE. Sign checked on an exponential toy: MLE bias 0.0253 (exact 1/(2n) ≈ 0.025), after the step 0.010 |
| D7 | bias gate = all within ±2 MCSE, OR (Holm over 23 at FWER 0.05 rejects none AND no \|bias\| > 0.05) |
| D8 | Track A loader reads `confusion.{tp,fp,tn,fn}`, cross-checks `operating.sensitivity/specificity` numerator/denominator, refuses on hash mismatch |
| D9 | Track C interface expects the covariate block (unchanged) |
| D10 | two-stage lock (unchanged) |
| D11 | PBA Se/Sp priors Jeffreys Beta(29.5, 1.5), Beta(24.5, 8.5); 200 draws. Validation main arm uses the same concentrations (ESS 31, 33) re-centred on each mechanism's truth |

## 3. Validation-gate results on synthetic data (loop-5 re-run)

Run: `src\integration_qba_pipeline.py --synthetic --reps 1000 --q1-reps 200 --sign-reps 200 --q3-reps 200 --pba-draws 200 --workers 8 --out output\integration_qba_synthetic_loop5_2026-12-14.json`,
seed 20261213 (the same seeds as v1, so the MLE column reproduces v1 exactly). Wall time 1174 s on 8 processes.

**Closed form, attenuation, signs:** unchanged and passing. Schoenfeld 195 and 387; enrolment 4.1 and
5.5; DerSimonian-Laird τ 0.582. Exposure-only attenuation z = 0.12 against the exact Cox limit. All 6 unadjusted sign gates pass.

**ADEMP at 1000 reps, 23 correctly specified mechanisms. Before is the plain MLE; after is the registered bias-reduced estimate:**

| Gate | Before (MLE) | After (bias-reduced) |
|---|---|---|
| \|bias\| ≤ 2 MCSE | 16 / 23 | **21 / 23** |
| Holm rejections (FWER 0.05) | 3 (sesp_0.97_0.75, sesp_0.81_0.68, hr2.0) | **0** |
| \|bias\| > 0.05 | sesp_0.81_0.68 (+0.236) | **sesp_0.81_0.68 (+0.52, MCSE 1.31)** |
| D7 bias gate | FAIL | **FAIL** (only because of sesp_0.81_0.68) |
| Coverage within 95% ± 2% | 21 / 23 (fails: prev0.65 0.929, sesp_0.81_0.68 0.898) | 21 / 23 (fails: sesp_0.81_0.68 0.921, q3corner e203 acc0.80 prev0.40 0.973) |
| Pooled coverage | 0.947 | 0.956 |

- After the step, the two mechanisms outside ±2 MCSE are the base case (−0.023, z −2.9) and pfp0.30 (−0.024, z −2.4). Neither is rejected by Holm (threshold p ≤ 0.05/23).
- The bias-reduced estimate tends to over-correct slightly (mostly negative biases of −0.005 to −0.023 at 110 events). Its coverage is slightly conservative (0.95-0.97), because the SE is the MLE's.
- **sesp_0.81_0.68 (Se + Sp = 1.49, 110 events): the one-step correction is unstable.** MCSE 1.31 implies an empirical SD of about 41 on the log scale, i.e. a few wild steps where the information is near-singular. The plain MLE was already biased there (+0.236). This condition is outside validated conditions under either estimator.
- **Plan 6.5 consequence (not loosened):** a gate fails, so Q3 and Q1 are reported from the simulation with the failure stated, and **Q2 does not run**. Section 6.5 also requires Q3/Q1 cells at Se/Sp 0.81/0.68 with about 110 events to be flagged as outside validated conditions.

**Q3 simulation subset (200 reps per power point; interim precision, departure SE about ±8%):** non-differential and adjusted cells
are within ±10% of the closed form in 7/8 cells; the adjusted HR 1.5 vs 2.0 at 0.99 cell is +6.1%.
Departures > 10%: exposure error ×1.5 in early events at accuracy 0.90 (−19%, −22%); p_FP 0.20 in every cell (+26% to +98%; the closed form has no false-event term).

**PBA (one synthetic base-case dataset, 200 draws, Jeffreys concentrations, true log HR 0.405):** naive 0.515;
main arm median 0.610 (95% 0.123 to 1.190); misspecified arm (−0.05) median 0.753 (0.050 to 1.767).

## 4. Compute (timed pilot, bias-reduced estimator)

Corrected fit 0.029 s at n = 150 and 0.125 s at n = 1800; base-case rep with 200 PBA draws 5.7 s.

| Workload (1000 reps) | CPU-hours |
|---|---|
| ADEMP 49 mechanisms, known bias parameters (measured: 899 s wall on 8 processes) | 0.52 |
| ADEMP 49 mechanisms, PBA 200 draws | 103.9 |
| ADEMP 25 core, PBA 200 draws | 42.2 |
| Q3 simulation (4 Se=Sp × 2 HR pairs × 7 conditions × 3 event levels), known parameters | 2.9 |
| same with PBA 200 draws | 583.2 |

Plan 5.4 rule triggers for ADEMP with PBA (104 > 48 CPU-hours), so only the 25 core mechanisms run (42 h).
Full PBA version ≈ 42 + 583 ≈ **625 core-hours** on HPC (embarrassingly parallel). The known-parameter version takes about 3.5 CPU-hours.

## 5. Interface for Track B and Track C (schema `integration-io/1`)

Files: `output/trackB_integration_inputs.json`, `output/trackC_integration_inputs.json` (exact names).
Common keys: `schema`, `track`, `plan_file`, `prereg_tag`, `registration_url` (http(s)), `generated_by` {`script`, `sha256`}.

Track B:
```json
{"exposure_status": "unexposed | possibly_exposed | exposed",
 "b2": {"numerator": 0, "denominator": 0, "ci_method": "clopper-pearson", "ci95": [0.0, 0.0]},
 "b2_decision_row": "a | b | c | d | e | f",
 "b2_by_mgmt": {"methylated": {"numerator": 0, "denominator": 0}, "unmethylated": {"numerator": 0, "denominator": 0}}}
```
The CI is recomputed (tolerance 1e-4). Row `a` must coincide with a CI lower bound > 0.40.

Track C (outcome-named keys refused anywhere; `contains_outcomes` must be `false`):
```json
{"contains_outcomes": false,
 "c0": {"n": 0, "tables": {"ascat3_vs_absolute": {"both_del": 0, "ref_only": 0, "alt_only": 0, "neither": 0},
                            "ascat3_vs_gistic2": {"both_del": 0, "ref_only": 0, "alt_only": 0, "neither": 0}}},
 "covariates": {"cdkn2a_hd_prevalence": 0.0,
                "mgmt_methylated_by_cdkn2a": {"hd": {"methylated": 0, "known": 0}, "no_hd": {"methylated": 0, "known": 0}},
                "age_mean_sd_by_cdkn2a": {"hd": [0.0, 0.0], "no_hd": [0.0, 0.0]},
                "kps_shift_sd_by_cdkn2a": null}}
```

Track A: `confusion.{tp, fp, tn, fn}` = 29, 8, 24, 1 and `operating.{sensitivity, specificity}.{numerator, denominator}`; SHA-256 as in section 1.

## 6. Remaining user actions to lock

1. Register `paper/integration_plan_loop5_2026-12-14.md` on OSF and paste the URL as `REGISTRATION_URL`.
2. Two-stage lock: when `output/trackB_integration_inputs.json` and `output/trackC_integration_inputs.json` exist, copy this file to
   `paper/integration_lock_2026-12-13.md`, add one `- sha256: <hash>  <path>` line for each export,
   regenerate the code hashes, and tag `integration-prereg-loop5`. `--real` refuses until then.
