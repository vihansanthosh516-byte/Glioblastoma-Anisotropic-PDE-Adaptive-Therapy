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


@pytest.mark.parametrize("seed", [0, 1])
def test_a_piece_with_little_evidence_loses_its_names(seed):
    rng = np.random.default_rng(seed)
    n = 600
    names, true = np.arange(n), np.arange(n)
    names[300:340] = np.arange(300, 340) + 70  # 40 rows that jump away from their given names
    known, value = np.ones(n, bool), rng.standard_normal(n)
    F = lambda r, m: -(value[r] - value[m] + noise[r])[:, None] ** 2
    out = []
    for size in (.1, 4.):  # clear rows and very unclear rows
        noise = size * rng.standard_normal(n)
        O = [np.arange(n)]
        fit, chance = W.pieces(names, np.zeros(n, int), O, [(0, 0)], true, known, F, np.array([1.]))
        out.append(((fit[300:340] > 2 * chance).any(), (fit[:300] > 2 * chance).all()))
    assert out[0] == (False, True) and not out[1][0]


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_names_stay_if_only_the_levels_help(seed):
    """no partner genes move together here, so the second pass has nothing to add and must not throw away what the levels showed"""
    rng = np.random.default_rng(seed)
    base, names = rng.standard_normal(1000), [f"p{i:05d}" for i in range(1000)]
    lab = lambda: (8 + .67 * base + .74 * rng.standard_normal(1000))[:, None] + .5 * rng.standard_normal((1000, 40))
    X, R = lab(), lab()
    got = W.repair(X, names, R, names, sure=.8)["name"]
    assert np.mean([g == t for g, t in zip(got, names)]) > .9
    got = W.repair(X[rng.permutation(1000)], names, R, names, sure=.8)["name"]
    assert sum(g is not None for g in got) == 0
