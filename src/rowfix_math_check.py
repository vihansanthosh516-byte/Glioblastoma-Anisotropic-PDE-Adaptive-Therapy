"""Second look at every step of theorems 1 to 6 with numbers that do not use rowfix_limits.py or rowfix_limits2.py.
python3 src/rowfix_math_check.py      Notes: paper/rowfix_math_check_2026-12-31.md"""
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import norm

OUT = Path(__file__).resolve().parent.parent / "output/rowfix_math_check_2026-12-31.json"
rng, R = np.random.default_rng(3), {}


def say(k, ok, **v):
    R[k] = dict(ok=None if ok is None else bool(ok), **{a: float(b) for a, b in v.items()})
    print(k, R[k], flush=True)


def edges(a, b, n):
    D = np.zeros((len(a), n))
    D[np.arange(len(a)), a] += 1
    D[np.arange(len(a)), b] -= 1
    return D


# theorem 1: eigenvalues, the determinant step and the expected value, for random wrong names and for shifts
top, gap, low, worst = 0, 9., 9., 0.
for _ in range(400):
    L, n, r = int(rng.integers(3, 25)), 60, rng.uniform(.2, .97)
    s, c = (1 - r * r) ** -.5, r * r / (8 * (1 - r * r))
    a = rng.permutation(n)[:L]
    b = rng.permutation(n)[:L]
    if (a == b).any():
        continue
    K = edges(a, b, n) @ edges(a, b, n).T
    top = max(top, np.linalg.eigvalsh(K)[-1])
    gap = min(gap, .5 * np.linalg.slogdet(np.eye(L) + 2 * c * K)[1] - L / 2 * math.log(s))
    i, k = int(rng.integers(0, 5)), int(rng.integers(1, 30))
    K = edges(np.arange(i, i + L), np.arange(i, i + L) + k, n)
    low = min(low, .5 * np.linalg.slogdet(np.eye(L) + 2 * c * K @ K.T)[1] - L * math.log((1 + s) / 2))
say("T1 largest eigenvalue at most 4", top <= 4 + 1e-9, largest=top)
say("T1 determinant step (slack, must be 0 or more)", gap > -1e-9, smallest=gap)
say("T1 shift step (slack, must be 0 or more)", low > -1e-9, smallest=low)
for r, L in ((.5, 30), (.8, 12), (.9, 6)):
    a, b, n = np.arange(L), np.arange(L) + 1, L + 1
    y = rng.standard_normal((400000, n))
    d = y[:, a] - y[:, b]
    p = norm.sf(r * np.sqrt((d ** 2).sum(1)) / (2 * math.sqrt(1 - r * r))).mean()
    s = (1 - r * r) ** -.5
    say(f"T1 one wrong place, r {r}, L {L}", p <= .5 * ((1 + s) / 2) ** -L <= .5 * s ** (-L / 2), exact=p, shift_bound=.5 * ((1 + s) / 2) ** -L, bound=.5 * s ** (-L / 2))
# theorem 2: what 2 ln(M) / I rows really give (the sentence in the first note was too strong)
say("T2 only a value: error allowed by theorem 1 at 2 ln(M)/I rows, and at 6/I rows more", None, at=.5, more=.5 * math.exp(-3))
# theorem 2 by full calculation: 4 places, 1 row, exact information by integration
g = np.linspace(-9, 9, 6001)
e, I = [], []
for _ in range(4000):
    y = rng.standard_normal(4)
    P = norm.pdf(g, .6 * y[:, None], .8)
    e.append(1 - P.max(0).sum() * (g[1] - g[0]) / 4)
    m = P.mean(0)
    I.append((np.where(P > 0, P * np.log(np.maximum(P, 1e-300) / np.maximum(m, 1e-300)), 0)).sum() * (g[1] - g[0]) / 4)
say("T2 information per row at most I", np.mean(I) <= -.5 * math.log(1 - .36), real=np.mean(I), limit=-.5 * math.log(1 - .36))
say("T2 error at least Fano", np.mean(e) >= 1 - (np.mean(I) + math.log(2)) / math.log(4), real=np.mean(e), limit=1 - (-.5 * math.log(1 - .36) + math.log(2)) / math.log(4))
# theorem 3: ball count by listing all orders of 7, and the example
n = 7
A = np.array([sum(i == j for i, j in enumerate(q)) for q in itertools.permutations(range(n))])
say("T3 ball count", all((A >= k).sum() <= math.factorial(n) / math.factorial(k) for k in range(1, n + 1)))
n, I1 = 54675, -.5 * math.log(1 - .81)
say("T3 only a value: the 18% example", None, chance=(n * I1 + math.log(2)) / math.lgamma(n / 2 + 1))
# theorem 4
G = np.abs(rng.standard_normal(4000000))
for r in (.5, .9):
    b = r / math.sqrt(2 * (1 - r * r))
    f, q = .5 - math.atan(b) / math.pi, norm.sf(b * G).mean()
    say(f"T4 r {r}", abs(f - q) < 5e-4, formula=f, simulated=q)
# theorem 5: exact chance for one wrong place, with dependent noise and an offset
bad = 0.
for _ in range(20):
    L = 8
    B = rng.standard_normal((L, L)) * .4
    S, m, d = B @ B.T + .1 * np.eye(L), rng.normal(0, .2, L), rng.normal(0, 1, L)
    e_ = rng.multivariate_normal(m, S, 100000)
    p = (((e_ + d) ** 2).sum(1) <= (e_ ** 2).sum(1)).mean()
    bad = max(bad, abs(p - norm.sf((d @ d + 2 * d @ m) / (2 * math.sqrt(d @ S @ d)))))
say("T5 formula for one wrong place", bad < .007, largest_gap=bad)
# theorem 6: chance that one wrong segment beats the truth, against its term in the sum
worst = -9.
for _ in range(30):
    L, J, k = int(rng.integers(1, 9)), int(rng.integers(0, 4)), rng.uniform(.5, 6)
    B = rng.standard_normal((L, L)) * .5
    S, d = B @ B.T + .05 * np.eye(L), rng.normal(0, 1, L)
    v = np.linalg.eigvalsh(S)[-1]
    e_ = rng.multivariate_normal(np.zeros(L), S, 60000)
    p = (-(d @ d + 2 * e_ @ d) / (2 * v) - k * J >= 0).mean()
    worst = max(worst, p - math.exp(-k * J / 2 - d @ d / (8 * v)) - 3 * math.sqrt(p * (1 - p) / 60000))
say("T6 one wrong segment stays under its term", worst <= 0, largest_excess=worst)
# theorem 6, all paths: 7 rows, 3 states, best path by listing all paths; the sum over segments by listing too
T, K, k, r = 7, 3, 1.5, .9
V = list(itertools.product(range(K), repeat=T))
truth, y = (0, 0, 0, 1, 1, 1, 1), rng.standard_normal((K, T)) * 2
Y = np.array([[y[s, i] for i, s in enumerate(q)] for q in V])
N = np.array([sum(a != b for a, b in zip(q, q[1:])) for q in V])
t, v = V.index(truth), 1 - r * r
x = r * Y[t] + math.sqrt(v) * rng.standard_normal((40000, T))
best = np.argmax(np.stack([-((x - r * q) ** 2).sum(1) / (2 * v) - k * j for q, j in zip(Y, N)]), 0)
real = (np.array(V)[best] != np.array(truth)).mean(0)
bound = np.zeros(T)
for q, j, Yq in zip(V, N, Y):
    w = [i for i in range(T) if q[i] != truth[i]]
    if w and w[-1] - w[0] + 1 == len(w):  # one wrong segment, equal to the truth elsewhere
        bound[w] += math.exp(-k * (j - N[t]) / 2 - r * r * ((Yq - Y[t]) ** 2).sum() / (8 * v))
say("T6 whole path, all rows under the bound", (real <= bound + 3 * np.sqrt(real / 40000)).all(), most_real=real.max(), bound_there=bound[real.argmax()])
OUT.write_text(json.dumps(R, indent=1))
C = [q["ok"] for q in R.values() if q["ok"] is not None]
print("checks that hold:", sum(C), "of", len(C))
