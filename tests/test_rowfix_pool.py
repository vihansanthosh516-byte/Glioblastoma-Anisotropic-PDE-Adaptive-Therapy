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


def test_agree_on_takes_the_longest_answer_without_names_that_most_runs_reject():
    a, b, c = ["p", "q", "r", "s", None], ["p", "x", None, None, None], ["p", "x", None, None, "t"]
    assert W.agree_on([b, a, c]) == (["p", None, "r", "s", None], 1)
    assert W.agree_on([[None, None], [None, None]])[0] == [None, None]


def test_repair_many_uses_the_lab_that_fits():
    """one lab is like the table, three have nothing in common with it"""
    rng = np.random.default_rng(2)
    n, base = [f"g{i:04d}" for i in range(1000)], rng.standard_normal(1000)
    lab = lambda b: (n, (8 + b)[:, None] + .4 * rng.standard_normal((1000, 12)))
    X, T = lab(base)[1], [lab(rng.standard_normal(1000)) for _ in range(3)] + [lab(base)]
    order = rng.permutation(1000)  # the right names stand in random order in the correct tables
    T = [([n[i] for i in order], V[order]) for _, V in T]
    bad = n[:400] + n[401:] + ["g0400"]  # one name lost, the rest one row too high
    r = W.repair_many(X, bad, T, sure=.8)
    assert np.mean([a == b for a, b in zip(r["name"], n)]) > .8
    assert np.mean([a is not None and a != b for a, b in zip(r["name"], n)]) < .05
    assert not any(W.repair_many(X[rng.permutation(1000)], bad, T, sure=.8)["name"])
