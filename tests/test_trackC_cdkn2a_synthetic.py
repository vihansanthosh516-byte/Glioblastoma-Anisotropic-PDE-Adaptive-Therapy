"""Track C loop 4: synthetic end-to-end run and known-HR recovery through the full MICE + Firth pipeline."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))
import trackC_cdkn2a_analysis as A  # noqa: E402
import trackC_cdkn2a_common as C  # noqa: E402
import trackC_cdkn2a_cohort as K  # noqa: E402


def test_pipeline_recovers_known_hr_on_large_synthetic_cohort():
    df, truth = A.simulate_cohort(seed=5, n_treated=3000, n_untreated=0)
    main = df[K.main_cohort_mask(df)].copy()
    main["cluster"] = C.merge_small_sites(main["tss"])
    d = A.endpoint_frame(main, "PFI", C.LANDMARK_DAYS)
    cfg = A.Config(m=2, cycles=3)
    r = A.estimate_once(d, A.model_covariates(main), "firth", ["absolute"], cfg, np.random.default_rng(1))
    # ASCAT3 is a 2% flip of truth (slight attenuation); site frailty adds a little more.
    assert abs(r["c2_loghr"] - math.log(1.5)) < 0.15
    # ABSOLUTE is noisier (sens .90, spec .94): its HR is attenuated relative to ASCAT3 -> Delta < 0
    assert r["c1_delta"]["absolute"] < 0


def test_synthetic_end_to_end_and_refuses_rerun(tmp_path):
    out = tmp_path / "syn"
    args = ["--synthetic", "--seed", "2", "--B", "6", "--m", "2", "--agreement-draws", "10",
            "--gate-n-sim", "40", "--outdir", str(out)]
    A.main(args)
    res = json.loads((out / "results.json").read_text())
    assert res["mode"] == "synthetic"
    assert set(res["c2"]) == {"OS", "PFI"}
    for ep in ("OS", "PFI"):
        assert res["c2"][ep]["label"] in {"harmful_consistent", "harmful_smaller", "excludes_published",
                                          "excludes_published_protective", "inconclusive", "not_estimable"}
        assert len(res["c2"][ep]["mgmt_tipping"]["labels"]) == len(C.TIPPING_DELTAS)
        assert res["selection_sensitivity"][ep]["a_all_comers_time0_diagnosis"]["n"] > res["c2"][ep]["n"]
    for h in res["c1"]["hypotheses"]:
        assert h["decision_margin_0.223"] in {"material", "detectable_but_small", "equivalent", "imprecise"}
    assert (out / "summary.md").read_text().startswith("# Track C loop 4 SYNTHETIC")
    with pytest.raises(C.OverwriteRefusedError):
        A.main(args)


def test_synthetic_forced_c1_path_runs_holm_and_tost(tmp_path):
    out = tmp_path / "syn_c1"
    A.main(["--synthetic", "--seed", "3", "--B", "12", "--m", "2", "--agreement-draws", "10",
            "--gate-n-sim", "30", "--force-c1", "--outdir", str(out)])
    res = json.loads((out / "results.json").read_text())
    c1 = res["c1"]
    assert res["c1_labels_run"] == ["absolute", "gistic"]
    assert c1["k_hypotheses"] == 4 and len(c1["hypotheses"]) == 4
    assert sorted(h["holm_rank"] for h in c1["hypotheses"]) == [1, 2, 3, 4]
    for h in c1["hypotheses"]:
        assert h["holm_p"] >= h["p_two_sided"] - 1e-12
        assert h["n_finite_draws"] <= 12
        lo, hi = h["simultaneous_ci_logratio"]
        assert lo <= hi
    assert all(res["gate"][a]["FORCED"] for a in ("absolute", "gistic"))


def test_force_c1_refused_in_real_mode():
    with pytest.raises(SystemExit):
        A.main(["--real", "--force-c1"])
