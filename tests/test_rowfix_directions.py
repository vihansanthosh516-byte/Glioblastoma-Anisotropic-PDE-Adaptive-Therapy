"""The partner clue from canonical correlation, and the return of names to a stretch that fits them."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import rowfix as W  # noqa: E402


def test_directions_tell_right_from_wrong_pairs():
    rng = np.random.default_rng(0)
    n = 4000
    load, base = rng.standard_normal((n, 4)), rng.standard_normal(n)
    lab = lambda m: (8 + base + .7 * rng.standard_normal(n))[:, None] + load @ rng.standard_normal((4, m)) + rng.standard_normal((n, m))
    X, R = lab(15), lab(30)
    x, sx, y, sy = [W.nscore(v) for v in (X.mean(1), X.std(1), R.mean(1), R.std(1))]
    a, o, t = np.split(rng.permutation(n), [1500, 3000])  # t is not used for learning
    P, Q = W.directions(X, R, x, y, sx, sy, a, a, (o, o))
    right, wrong = (P[t] * Q[t]).sum(1), (P[t] * Q[rng.permutation(t)]).sum(1)
    assert (right[:, None] > wrong[None]).mean() > .85
    # the raw score is too sure of itself when the data are not normal; evidence() scales it afterwards


def test_refill_only_if_the_rows_fit():
    n = 300
    name, bd, known = np.arange(n), np.zeros(n, int), np.ones(n, bool)
    name[100:150] = -1
    run = lambda e: W.refill(name, bd, [np.arange(n)], [(0, 0)], known, lambda r, m: np.full((len(r), 1), e), np.array([1.]), [], -3.)
    assert (run(1.)[0] == np.arange(n)).all() and run(1.)[1].sum() == 50
    assert not run(.1)[1].any()


def test_directions_are_learned_without_wrong_sure_rows():
    """10% of the sure rows have a wrong name. With an exact copy, right and wrong pairs must still be told apart almost perfectly."""
    rng = np.random.default_rng(1)
    n = 6000
    X = (8 + rng.standard_normal(n))[:, None] + rng.standard_normal((n, 4)) @ rng.standard_normal((4, 15)) + rng.standard_normal((n, 15))
    x, sx = W.nscore(X.mean(1)), W.nscore(X.std(1))
    row, nam = np.arange(4000), np.arange(4000)
    c = rng.choice(4000, 400, replace=False)
    nam[c] = nam[np.roll(c, 1)]
    b, P, Q, _ = W.evidence(X, X, x, x, sx, sx, row, nam)
    t = np.arange(4000, n)  # not used for learning
    e = lambda m: W.features(x, x, sx, sx, P, Q, t, m) @ b
    assert np.quantile(e(t), .01) > np.quantile(e(rng.permutation(t)), .99)
