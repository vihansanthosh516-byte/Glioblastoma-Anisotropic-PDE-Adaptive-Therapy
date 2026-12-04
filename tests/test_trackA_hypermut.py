"""Small tests for the Track A hypermutation dev pipeline (development, exploratory)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "trackA"))

import hypermut_data as hd  # noqa: E402
import hypermut_models as hm  # noqa: E402


def test_label_rule_synthetic_counts():
    assert hd.hypermut_label(None, 360) == (0, "mutation_count_gap_rule")
    assert hd.hypermut_label(None, 361) == (1, "mutation_count_gap_rule")
    assert hd.hypermut_label("NA", 1000)[0] == 1
    assert hd.hypermut_label(None, None) == (None, "unknown")
    # 2019 flag wins over the count
    assert hd.hypermut_label("Yes", 10) == (1, "2019_flag")
    assert hd.hypermut_label("No", 5000) == (0, "2019_flag")


def _toy(n=40, seed=0):
    rng = np.random.default_rng(seed)
    d = {"y": (np.arange(n) % 4 == 0).astype(int), "mgmt": rng.integers(0, 2, n).astype(float),
         "cycles": rng.integers(0, 13, n).astype(float), "myc_gain": rng.integers(0, 2, n).astype(float),
         "cdkn2a_del": rng.integers(0, 2, n).astype(float),
         "hallmark": rng.normal(5, 2, (n, 6))}
    d["mgmt"][3] = np.nan
    d["cycles"][5] = np.nan
    for g in hm.FoldFeatures.GENES:
        d[g] = rng.normal(3, 1, n)
    return d


def test_no_leakage_scaler_fit_on_train_only():
    d = _toy()
    tr, te = np.arange(0, 30), np.arange(30, 40)
    ff = hm.FoldFeatures().fit(hm.subset(d, tr))
    # statistics equal those computed from train rows alone
    assert np.allclose(ff.hm_mu, d["hallmark"][tr].mean(axis=0))
    assert np.isclose(ff.med["cycles"], np.nanmedian(d["cycles"][tr]))
    # corrupting the test rows must not change fitted statistics or train transform
    d2 = {k: (v.copy() if hasattr(v, "copy") else v) for k, v in d.items()}
    d2["hallmark"][te] += 1000.0
    d2["expr_MKI67"][te] = 1e6
    ff2 = hm.FoldFeatures().fit(hm.subset(d2, tr))
    assert np.allclose(ff.hm_mu, ff2.hm_mu) and ff.mu == ff2.mu and ff.sd == ff2.sd
    names = hm.FEATURE_SETS["NEW"]
    assert np.allclose(ff.transform(hm.subset(d, tr), names), ff2.transform(hm.subset(d2, tr), names))
    # train columns are standardised using train stats only
    X = ff.transform(hm.subset(d, tr), names)
    assert np.allclose(X.mean(axis=0), 0, atol=1e-8)
    # test predictions depend on the train fit only: changing test labels changes nothing
    d3 = dict(d)
    d3["y"] = d["y"].copy()
    d3["y"][te] = 1 - d3["y"][te]
    assert np.allclose(hm.fit_predict(d, tr, te, names), hm.fit_predict(d3, tr, te, names))


def test_feature_set_columns():
    fs = hm.FEATURE_SETS
    assert fs["B1_MGMT"] == ["mgmt", "mgmt_missing"]
    assert fs["B2_MGMT_cycles"] == ["mgmt", "mgmt_missing", "cycles", "cycles_missing", "cycles_zero"]
    assert fs["B3_CELLO2_features"] == ["expr_MKI67", "myc_gain", "myc_target_score", "cdkn2a_del"]
    new = fs["NEW"]
    for c in ["expr_MSH6", "expr_MSH2", "expr_MLH1", "expr_PMS2", "expr_RAD18", "expr_MKI67",
              "myc_target_score", "mgmt", "cycles", "mgmt_x_cycles"]:
        assert c in new
    assert "myc_gain" not in new and "cdkn2a_del" not in new
    ab = hm.ABLATIONS
    assert not any(c in ab["NEW_minus_MMR"] for c in hm.MMR)
    assert "expr_RAD18" not in ab["NEW_minus_RAD18"]
    assert "expr_MKI67" not in ab["NEW_minus_MKI67"]
    assert "myc_target_score" not in ab["NEW_minus_MYC_target"]
    assert not any(c in ab["NEW_minus_cycles_terms"] for c in hm.CYC_TERMS)
    assert "mgmt" in ab["NEW_minus_cycles_terms"]
    # every named column is actually produced by the builder
    ff = hm.FoldFeatures().fit(_toy())
    for names in list(fs.values()) + list(ab.values()):
        assert ff.transform(_toy(), names).shape[1] == len(names)
