"""Phase 2 tests for src/integration_qba_harness.py (paper/FIX_PLAN_2026-12-20.md)."""
import json
from pathlib import Path

import numpy as np
import pytest

import integration_qba_harness as H
from integration_qba_learn import FINE

ROOT = Path(H.__file__).resolve().parent.parent


def test_bias_for_rejects_unidentified():
    with pytest.raises(Exception):
        H.bias_for(0.5, 0.5, 0.0)


def test_bias_for_keeps_all_fields():
    b = H.bias_for(0.9, 0.8, 0.1, fp_diff_x=1.5, fp_rr_mgmt=0.7)
    assert (b.fp_diff_x, b.fp_rr_mgmt) == (1.5, 0.7)


def test_every_method_gets_same_se_sp(monkeypatch):
    seen = {}

    def fake_mcsimex(d, se, sp, rng):
        seen["mc"] = (se, sp)
        return np.array([0.0, 1.0])

    def fake_one(d, bias):
        seen["ours"] = (bias.se, bias.sp)
        return np.zeros(20)

    monkeypatch.setattr(H, "mcsimex", fake_mcsimex)
    monkeypatch.setattr(H.L, "one", fake_one)
    rng = np.random.default_rng(0)
    d = H.gen_single(rng, 50, 30, 0.4, 0.1, 0.92, 0.83)
    H.fit_row(d, H.bias_for(0.88, 0.81, 0.1), rng)
    assert seen["mc"] == seen["ours"] == (0.88, 0.81)


def test_exact_interval_on_quadratic():
    fl = np.atleast_2d(-0.5 * ((FINE - 0.3) / 0.2) ** 2)
    lo, hi = H.exact_interval(fl, 1.0, np.inf)
    h = 1.959963984540054 * 0.2
    assert abs(lo[0] - (0.3 - h)) < 1e-3 and abs(hi[0] - (0.3 + h)) < 1e-3


def test_coverage_has_no_slack():
    cov = H.coverage(np.array([0.0]), np.array([1.0]), np.array([1.005]))
    assert cov[0] == 0.0


def test_generator_shapes_and_error_rates():
    rng = np.random.default_rng(1)
    d = H.gen_single(rng, 20000, 5000, 0.0, 0.0, 0.92, 0.83)
    x, w = d.x_true, d.x_obs
    assert abs(w[x == 1].mean() - 0.92) < 0.02 and abs(1 - w[x == 0].mean() - 0.83) < 0.02
    assert d.event.sum() == 5000


@pytest.mark.skipif(not (ROOT / "output/integration_v10_test.npz").exists(), reason="v10 npz is local only")
def test_frozen_v10_reproduces_saved_rmse():
    arr = np.load(ROOT / "output/integration_v10_test.npz")["arr"]
    saved = json.loads((ROOT / "output/integration_v10_test_2026-12-19.json").read_text())
    beta = np.array([c[0] for c in H.V10_CELLS])
    est = H.v10_blend(arr, 0.92, 0.83)
    rmse = H.rmse_by_cell(est, beta, arr.shape[1])
    ours = saved["methods"]["ours"]["rmse_by_cell"]
    assert np.allclose(np.round(rmse, 4), ours, atol=1e-4)
