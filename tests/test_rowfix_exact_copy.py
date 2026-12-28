"""rowfix must not go silent when the correct table is a copy of the same data (found after locked test 3). Made-up numbers only."""
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import rowfix as W


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_exact_copy_gets_names(seed):
    rng = np.random.default_rng(seed)
    n = 8000
    ids = sorted(f"{i}_at" for i in rng.choice(300000, n, replace=False))
    V = rng.gamma(4, 2, n)[:, None] + (rng.normal(size=(n, 8)) * rng.gamma(1, .5, (n, 1))) @ rng.normal(size=(8, 16)) + rng.normal(0, .4, (n, 16))
    bad = sorted(ids, key=lambda k: int(k[:-3]))  # values in text order, names in number order
    r = W.repair(V, bad, V, ids)
    right = np.mean([a == b for a, b in zip(r["name"], ids)])
    wrong = np.mean([a is not None and a != b for a, b in zip(r["name"], ids)])
    assert right > .95 and wrong < .01, (right, wrong)
