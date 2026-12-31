"""Several correct tables as one reference."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import rowfix as W  # noqa: E402


def test_pool_keeps_names_that_most_labs_have():
    rng = np.random.default_rng(0)
    n, base = [f"g{i}" for i in range(400)], 8 + 2 * rng.standard_normal(400)
    lab = lambda k, m: (n[:k], base[:k, None] + rng.standard_normal((k, m)))
    ids, R, (level, spread) = W.pool([lab(400, 10), lab(400, 90), lab(200, 5)])
    assert set(ids) == set(n) and R.shape == (400, 105) and level.shape == spread.shape == (400, 3)
    assert np.isfinite(R).all() and np.isfinite(level).all() and np.isfinite(spread).all()
    # the usual level is the mean over labs, not over samples
    assert np.allclose(R.mean(1), level.mean(1), atol=.02)


def test_weigh_finds_the_lab_that_is_alike():
    rng = np.random.default_rng(1)
    L = rng.standard_normal((3000, 5))
    x, k = L[:, 2] + .3 * rng.standard_normal(3000), np.arange(1500)
    assert np.corrcoef(W.weigh(x, L, k, k)[1500:], x[1500:])[0, 1] > .9
    assert np.allclose(W.weigh(x, L, k[:0], k[:0]), L.mean(1))
