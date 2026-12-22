"""Checks of the branch-trained scan policy (SIMULATION)."""
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("sklearn")
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import trackc_branch_policy as bp  # noqa: E402
import trackc_calibration as cal  # noqa: E402
import trackc_ppo_baseline as ppo  # noqa: E402
import trackc_sim as tc  # noqa: E402

WORLD = dict(world=0, log_r_shift=0.1, log_m_scale_non=-2.0, log_f0_shift=1.0, B0_center=0.25, c=0.1, q=0.33,
             drift=0.2, mu=0.01, nu=0.01)


class Reader:
    """Stand-in policy: reacts to the last reading, the noise level and the courses given."""

    def choose(self, k, X, n):
        return np.where(X[:, 4] > 0.05, 3, (X[:, 2].astype(int) + k) % 4)


def test_training_engine_matches_the_benchmark_simulator(monkeypatch):
    n, seed = 60, [1, 2]
    scen = cal.draw_patients(WORLD, n, [7, 8])
    monkeypatch.setattr(bp, "DT_TRAIN", tc.DT)
    noise = np.random.default_rng(seed).standard_normal((n, tc.N_CYCLES))[:, ::bp.EVERY][:, :bp.N_EPOCHS]
    st = bp.State(scen, noise)
    for k in range(bp.N_EPOCHS):
        st.scan(k)
        st.step(k, bp.act_state(Reader(), k, st))
    out = tc.simulate_two_endpoints(dict(scen, scan_every=np.full(n, 3)), bp.BranchPolicy(Reader()), seed=seed,
                                    stop_endpoint="observed_two_scan", course_cutoff_days=bp.TAU)
    want = np.minimum(np.minimum(out["ttp_baseline"], out["ttp_rano"]), bp.TAU) - 5 * out["courses_through_cutoff"]
    np.testing.assert_allclose(st.value("robust", 5.0), want, atol=1e-6)
    assert len(np.unique(out["courses_through_cutoff"])) > 2


def test_policy_sees_only_sigma_and_respects_the_budget():
    n = 20
    scen = cal.draw_patients(WORLD, n, [3])
    policy = bp.BranchPolicy(Reader())
    seen = {}
    reset = policy.reset
    policy.reset = lambda s, r: (seen.update(s), reset(s, r))[1]
    out = tc.simulate_two_endpoints(dict(scen, scan_every=np.full(n, 3)), policy, seed=[4],
                                    stop_endpoint="observed_two_scan")
    assert set(seen) == {"sigma"} and out["courses"].max() <= tc.BUDGET


def test_branches_share_patients_and_noise():
    X, G = bp.branch_job((cal.draw_patients(WORLD, 50, [5]), [6], 8, [None] * bp.N_EPOCHS, None, "robust", 5.0))
    assert X.shape[0] == G.shape[0] and G.shape[1] == 4
    done = np.isclose(G[:, 1] - G[:, 0], -5.0)              # already progressed: a course only costs 5 days
    assert done.any() and (G[:, 1] - G[:, 0] >= -5.0 - 30).all()


def test_rival_input_layout():
    for k in range(bp.N_EPOCHS):
        X = np.arange(2 * (5 + 2 * k + (2 if k else 0)), dtype=float).reshape(2, -1)
        assert ppo.pad(k, X).shape == (2, ppo.DIM) and ppo.pad(k, X)[0, 23 + k] == 1
