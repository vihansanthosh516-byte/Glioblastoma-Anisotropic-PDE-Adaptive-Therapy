"""The fast path bound must equal the sum over every wrong segment, written out by hand for a small case."""
import itertools
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from rowfix_limits2 import path_bound  # noqa: E402


def test_path_bound_matches_full_sum():
    n, M, k = 5, 3, 3.0
    a = np.array([0, 0, 1, 1, 2])
    w = np.random.default_rng(1).uniform(.001, .02, (n, M))
    w[np.arange(n), a] = 1
    want = np.zeros(n)
    for u in range(n):
        for v in range(u, n):
            for p in itertools.product(range(M), repeat=v - u + 1):
                if any(q == a[u + i] for i, q in enumerate(p)):
                    continue
                full = a.copy()
                full[u:v + 1] = p
                jumps = (np.diff(full) != 0).sum() - (np.diff(a) != 0).sum()
                want[u:v + 1] += np.exp(-k * jumps / 2) * w[np.arange(u, v + 1), list(p)].prod()
    assert want.max() < 1
    np.testing.assert_allclose(path_bound(w, a, k), want)
