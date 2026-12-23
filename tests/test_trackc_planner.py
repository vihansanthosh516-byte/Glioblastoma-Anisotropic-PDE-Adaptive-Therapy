"""The planner's fast tumor step must agree with the benchmark simulator."""
import numpy as np

import trackc_branch_policy as bp
import trackc_calibration as cal
import trackc_planner as pl

WORLD = dict(world=0, log_r_shift=0.1, log_m_scale_non=-2.0, log_f0_shift=0.8, B0_center=0.3, c=0.1, q=0.3, drift=0.2,
             mu=0.01, nu=0.01)


def test_fast_engine_matches_training_engine():
    scen = cal.draw_patients(WORLD, 300, [1, 2])
    rng = np.random.default_rng(3)
    noise, acts = rng.standard_normal((300, bp.N_EPOCHS)), rng.integers(0, 4, (300, bp.N_EPOCHS))
    ref = bp.State(scen, noise)
    P = pl.bank(scen)
    st, o = pl.init_particles(P), np.zeros((300, 4))
    for k in range(bp.N_EPOCHS):
        ref.scan(k)
        for i in range(300):
            y = pl._true_scan(st[i], P[i], k) + noise[i, k] * scen["sigma"][i]
            assert abs(y - ref.y[i, k]) < 1e-3
            pl._obs(y, k, o[i])
            pl._epoch(st[i], P[i], int(acts[i, k]) if o[i, 3] == 0 else 0, k)
        assert (o[:, 3].astype(bool) == ref.obs[3]).all()
        ref.step(k, acts[:, k])
    v = np.array([pl._value(s, 5.0) for s in st])
    assert np.abs(v - ref.value("robust", 5.0)).max() < 0.2
