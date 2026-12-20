"""Phase 3 tests for src/integration_qba_gen3.py (paper/FIX_PLAN_2026-12-20.md)."""
import numpy as np

import integration_qba_gen3 as G
import integration_qba_learn as L

COEFS = {"a0": 0.0, "a_age": 0.5, "a_mgmt": -0.5}


def test_default_cell_is_correctly_specified():
    c = G.Cell(beta=0.4, pfp_true=0.1, pfp_assumed=0.1)
    assert c.weibull_k == 1.0 and c.beta_late is None and c.onset_true is None
    assert not c.confound and not c.purity_diff


def test_admin_stop_gives_nev_events_without_dropout():
    d = G.gen(np.random.default_rng(0), G.Cell(0.4, 0.0, 0.0, cens=0.0), COEFS)
    assert d.event.sum() == 220


def test_dropout_fraction_near_target():
    c = G.Cell(0.0, 0.0, 0.0, cens=0.2, n=20000, nev=20000)
    d = G.gen(np.random.default_rng(1), c, COEFS)
    assert abs((1 - d.event).mean() - 0.2) < 0.02


def test_purity_diff_keeps_mean_se_and_links_error_to_purity():
    c = G.Cell(0.0, 0.0, 0.0, purity_diff=True, n=40000, nev=40000, cens=0.0)
    d = G.gen(np.random.default_rng(2), c, COEFS)
    pos = d.x_true == 1
    assert abs(d.x_obs[pos].mean() - c.se) < 0.02
    low = d.purity < np.median(d.purity)
    assert d.x_obs[pos & low].mean() < d.x_obs[pos & ~low].mean()


def test_confounding_sign():
    c = G.Cell(0.0, 0.0, 0.0, confound=True, n=20000, nev=20000, cens=0.0)
    d = G.gen(np.random.default_rng(3), c, COEFS)
    assert np.corrcoef(d.x_true, d.z[:, 0])[0, 1] > 0.05
    assert np.corrcoef(d.x_true, d.z[:, 1])[0, 1] < -0.05


def test_time_varying_beta_late_zero_reduces_late_contrast():
    def late_time_x1(beta_late):
        c = G.Cell(1.0, 0.0, 0.0, beta_late=beta_late, n=40000, nev=40000, cens=0.0)
        d = G.gen(np.random.default_rng(4), c, COEFS)
        late = d.time > G.T_SWITCH
        return np.median(d.time[late & (d.x_true == 1)])

    # beta drops to 0 after the switch, so x=1 patients who reach it progress later than under constant beta 1
    assert late_time_x1(0.0) > 1.3 * late_time_x1(None)


def test_validation_posterior_recovers_rates():
    v = G.validation(np.random.default_rng(5), 0.92, 0.83, n_val=20000)
    assert abs(v.se_hat - 0.92) < 0.01 and abs(v.sp_hat - 0.83) < 0.01
    assert v.se_hat + v.sp_hat > 1


def test_psp_naive_censors_events_in_window():
    t = np.array([5.0, 20.0, 30.0, 8.0])
    e = np.array([1, 1, 0, 1])
    _, e2 = G.psp_censor(t, e, 12.0)
    assert e2.tolist() == [0, 1, 0, 0]


def test_pba_with_identical_draws_equals_single_curve():
    rng = np.random.default_rng(6)
    row = np.r_[np.zeros(5), -0.5 * ((L.COARSE - 0.3) / 0.3) ** 2 - 7.0]
    single = L.fine_curves(row[None, None, :])[0]
    mixed = G.pba_fine([row[5:], row[5:], row[5:]])
    assert np.allclose(single, mixed, atol=1e-9)
    assert rng is not None
