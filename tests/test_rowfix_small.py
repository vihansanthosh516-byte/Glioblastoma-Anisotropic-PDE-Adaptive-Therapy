"""Small tables in which the levels agree only weakly with the reference: rowfix must repair them if the partner genes confirm the names,
and must give no names if the rows are in random order."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import rowfix as W  # noqa: E402


def make(seed, n=1000):
    """two labs, 40 samples each; the usual levels agree with a correlation of about 0.45, groups of genes move together in both labs"""
    rng = np.random.default_rng(seed)
    load, base = rng.standard_normal((n, 6)), rng.standard_normal(n)
    lab = lambda: (8 + .67 * base + .74 * rng.standard_normal(n))[:, None] + load @ rng.standard_normal((6, 40)) * .5 + .5 * rng.standard_normal((n, 40))
    return [f"p{i:05d}" for i in range(n)], lab(), lab()


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_weak_levels_are_repaired(seed):
    names, X, R = make(seed)
    got = W.repair(X[:-2], names[:400] + names[402:], R, names, sure=.8)["name"]  # two names lost, all rows below have a wrong name
    assert np.mean([g == t for g, t in zip(got, names)]) > .8
    assert np.mean([g is not None and g != t for g, t in zip(got, names)]) < .02


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_random_order_stays_without_names(seed):
    names, X, R = make(seed)
    got = W.repair(X[np.random.default_rng(seed + 9).permutation(len(X))], names, R, names, sure=.8)["name"]
    assert sum(g is not None for g in got) == 0
