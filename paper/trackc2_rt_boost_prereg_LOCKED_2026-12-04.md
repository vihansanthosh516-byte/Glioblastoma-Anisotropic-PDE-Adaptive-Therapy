# Track C2: radiotherapy + hypoxia-targeted boost (LOCKED, 2026-12-04)

SIMULATION ONLY; all ranges assumed. Code `src/trackc2_rt_boost.py` (hash in result). Frozen Track C code untouched. One local run (no HPC): `py -3.14 src/trackc2_rt_boost.py --eval` (seeds 900000-900199, 200 worlds x 150 patients). Refuses to overwrite `output/trackc2_rt_boost/eval_result.json`.

## Why

Track C modelled TMZ only. Standard care starts with 60 Gy / 30 fractions plus TMZ. Radiation is added with the linear-quadratic form and oxygen enhancement ratio used by the Chung/Yankeelov group (Christenson et al., BMC Cancer 2025, doi 10.1186/s12885-025-14557-3, read directly; alpha/beta = 10 Gy). That paper does not test a boost; dose escalation appears only in its references.

## Questions

1. Primary: at EQUAL integral dose, does an image-guided 75 Gy boost to hypoxic regions beat spreading the same extra dose uniformly? (image_boost - uniform_esc, days to progression)
2. Integration (EARF-style, new): does weighting the boost by a lower credible bound of imaging reliability beat both full image-guided boosting and uniform escalation?
3. Descriptive: uniform escalation vs standard 60 Gy; oracle boost vs uniform.

## Rules

Per world: mean over patients of the paired difference. Across worlds: mean and normal 95% CI.
- Primary PASS iff CI lower bound > 0 AND mean >= 14 days.
- Integration PASS iff reliab_vs_image and reliab_vs_uniform both have CI lower bound > 0.

## Development (seeds 1000-1039; 40 worlds x 150 patients), stated before the run

image_vs_uniform +0.22 days (sd 0.48); reliab_vs_image -0.20; reliab_vs_uniform +0.02; uniform_vs_standard +15.30; oracle_vs_uniform -0.32. Diagnostic: the oracle-minus-uniform gain depends on reoxygenation rate kappa and is not monotone (kappa 0.001: -11.4 / -4.4 days at OER 1.5 / 3.0; kappa 0.02: +1.3 / +4.1; kappa 0.2: -3.4 / -6.8). Expected outcome: primary FAIL, integration FAIL, escalation itself positive.

## Weak points

- Lumped 4-compartment model, no space; hypoxic cells grow slower (g < 1), so diverting dose to them can delay regrowth less than dosing fast normoxic cells.
- Boosted volume equals the true hypoxic share; no normal-tissue toxicity term beyond the 75 Gy cap.
- Closest prior art not exhaustively checked (dose painting with reoxygenation modelling, e.g. Toma-Dasu; GBM digital twins optimizing RT, e.g. Chaudhuri et al. 2023).
