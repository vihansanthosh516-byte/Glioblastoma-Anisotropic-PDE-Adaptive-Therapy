# Erratum to the v10 lock (2026-12-20)

Lock: `paper/integration_v10_single_caller_lock_2026-12-19.md` (pushed f92a09c). The lock is not edited.

1. Line 11 says Se 0.92, Sp 0.83 were "measured on real TCGA labels". Correct wording: these are rounded
   AGREEMENT rates of GISTIC with ASCAT3 (0.915 / 0.823, n 426; 0.896 / 0.841 in the n 140 cohort;
   `output/integration_label_error_check_2026-12-19.json`). ASCAT3 is not a gold standard. True accuracy is unknown.
2. The lock does not say that the reported interval comes from the full correction profile, while the point
   estimate is the v7d blend (`src/integration_qba_v10_test.py:52-56`). The 0.961 coverage is the coverage
   of the correction interval, not of the blend.
3. The lock does not state the 0.01 slack in the coverage check (`src/integration_qba_v10_test.py:65`).
4. All methods received the true Se, Sp and p_fp, and the data were made with the same model that the
   correction fits. The test is easier than real use.

None of these changes the v10 verdict (FAIL, 2 of 9 rules).
