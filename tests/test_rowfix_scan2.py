import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import rowfix_scan2 as Q
import rowfix_scan2_real as L


def sample(fit, low=0., negative=0.):
    return dict(kind="", rows=20000, fit=fit, low=low, negative=negative, values=5000)


def test_flag_uses_the_middle_of_the_chip_and_skips_ratios():
    R = [dict(chip="a", look=[sample(.93)]) for _ in range(9)] + [dict(chip="a", look=[sample(.6)]), dict(chip="a", look=[sample(0., negative=.5)]), dict(chip="a", look=[sample(.9, low=.4)])]
    lim = Q.limits(R)
    assert abs(lim["a"] - .68) < 1e-9
    assert [Q.flagged(r, lim) for r in R] == [False] * 9 + [True, False, True]


def test_truth_from_the_raw_table():
    rng = np.random.default_rng(0)
    raw = [f"p{i}" for i in range(3000)]
    R = np.exp(rng.normal(size=(3000, 4)))
    order = rng.permutation(3000)
    V = np.log2(R[order] * 3 + 1)  # the published values: another scale and another row order
    true = [raw[i] for i in order]
    got, fit = L.truth(true, V, raw, R)
    assert min(fit) > .99
    named = [(a, b) for a, b in zip(got, true) if a]
    assert len(named) > 2500 and all(a == b for a, b in named)
