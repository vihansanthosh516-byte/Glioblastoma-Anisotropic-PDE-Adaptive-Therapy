"""Toy feasibility geometry for bulk expression mixtures. No patient records or model fit."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parents[1] / 'output' / 'trackA_purity_geometry.json'


def interval(x, background, rho, weights):
    x = np.asarray(x, dtype=float)
    background = np.asarray(background, dtype=float)
    weights = np.asarray(weights, dtype=float)
    lower, upper = rho
    assert 0 < lower <= upper <= 1 and (x >= 0).all() and (background >= 0).all()
    assert np.allclose(background.sum(axis=0), x.sum())
    recovery = np.column_stack([x, -background])
    objective = weights @ recovery
    equality = np.r_[1., -np.ones(background.shape[1])][None, :]
    constraints = dict(A_ub=-recovery, b_ub=np.zeros(len(x)), A_eq=equality,
                       b_eq=[1.], bounds=[(1./upper, 1./lower)]+[(0., None)]*background.shape[1])
    extreme = []
    for sign in (1., -1.):
        result = linprog(sign*objective, method='highs', **constraints)
        if result.status == 2:
            assert not extreme
            return None
        if not result.success:
            raise RuntimeError(result.message)
        q = 1./result.x[0]
        fractions = q*result.x[1:]
        tumor = recovery @ result.x
        assert min(tumor) >= -1e-8
        assert np.allclose(q*tumor + background@fractions, x, atol=1e-8)
        extreme.append(dict(score=float(tumor@weights), tumor=tumor.tolist(), q=float(q),
                            background_fractions=fractions.tolist()))
    assert extreme[0]['score'] <= extreme[1]['score']+1e-9
    return dict(minimum=extreme[0], maximum=extreme[1])


def main():
    ref = np.array([[0,6],[7,1],[3,3]], dtype=float)
    weights = np.array([1,-1,0], dtype=float)
    rho = (.5,.8)
    common = interval([3,4,3], ref, rho, weights)
    distinct = interval([8,1,1], ref, rho, weights)
    incompatible = interval([4,6,0], ref, rho, weights)
    assert incompatible is None
    assert np.allclose([common['minimum']['score'],common['maximum']['score']], [-7,5])
    assert np.allclose([distinct['minimum']['score'],distinct['maximum']['score']], [7.5,10])
    assert common['maximum']['score'] < distinct['minimum']['score']
    rng = np.random.default_rng(20261214)
    for _ in range(200):
        q = float(rng.uniform(*rho))
        m = 10*rng.dirichlet(np.ones(3))
        v = (1.-q)*rng.dirichlet(np.ones(2))
        x = q*m + ref@v
        result = interval(x, ref, rho, weights)
        assert result['minimum']['score']-1e-8 <= weights@m <= result['maximum']['score']+1e-8
    result = dict(scope='Synthetic normalized expression only. No biological validation or probability calibration.',
                  background_columns=ref.tolist(), rna_fraction_bounds=list(rho), weights=weights.tolist(),
                  observation_1=dict(components=[3,4,3],interval=common),
                  observation_2=dict(components=[8,1,1],interval=distinct),
                  incompatible_observation=[4,6,0], incompatible_interval=incompatible,
                  known_mixtures_contained=200,
                  limits='Known mixtures were constructed inside the reference set. Coverage is a numerical identity check. It does not estimate biological coverage of the proposed bounds.')
    OUT.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n","utf8")
    assert result == json.loads(OUT.read_text("utf8"))
    print([common['minimum']['score'],common['maximum']['score']],
          [distinct['minimum']['score'],distinct['maximum']['score']],incompatible)


if __name__=='__main__':
    main()
