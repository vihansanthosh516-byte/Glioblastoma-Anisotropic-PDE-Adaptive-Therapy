"""Track C: our controller as one network that predicts the gain (days) of 1, 2 or 3 courses at a scan. SIMULATION ONLY.

Same idea as trackc_branch_policy (a known type of method, see paper/trackc_branch_policy_prior_art_2026-12-22.md): every action
is simulated for the same patient with the same noise and the current policy decides later. New here: the fast engine gives
many more practice patients, one network covers all scans, and the cost per course is an INPUT, so one policy serves any cost
from 0 to 10 days. Training uses practice worlds only.
"""
from __future__ import annotations

import numpy as np
from numba import njit

import trackc_planner as pl
import trackc_ppo_baseline as ppo
from trackc_planner import FAST, K, TB, TR, USED, _epoch, _net, _obs, _true_scan, _value

DIM = ppo.DIM + 1                                          # pad() inputs plus the cost per course
PEN_MAX = 10.0


@njit(cache=True, fastmath=FAST)
def _choose(k, y, a, used, sigma, pen, o, W, b, z, h, g, q):
    _net(k, y, a, used, sigma, o, W, b, z, h, g, q)
    return int(np.argmax(q))


@njit(cache=True, fastmath=FAST)
def generate(P, sig, pens, W, b, explore, seed):
    """One decision per patient at a random scan: (inputs, returns of the 4 actions, kept flag)."""
    np.random.seed(seed)
    n = len(P)
    X, G, keep = np.zeros((n, DIM), np.float32), np.zeros((n, 4), np.float32), np.zeros(n, np.bool_)
    z, h, g, q = np.empty(W[0].shape[1]), np.empty(W[0].shape[0]), np.empty(W[1].shape[0]), np.empty(4)
    st0 = pl.init_particles(P)
    for i in range(n):
        s, p, sg, pen = st0[i], P[i], sig[i], pens[i]
        y, a, o, e = np.zeros(K), np.zeros(K), np.zeros(4), np.random.standard_normal(K)
        k = np.random.randint(0, K)
        rnd, front = np.random.random() < explore, np.random.randint(0, K + 1)
        z[DIM - 1] = pen / 5
        for j in range(k + 1):
            y[j] = _true_scan(s, p, j) + sg * e[j]
            _obs(y[j], j, o)
            if o[3] > 0 or j == k:
                break
            c = 3 if j < front else 0
            if not rnd:
                c = _choose(j, y, a, s[USED], sg, pen, o, W, b, z, h, g, q)
            if np.random.random() < (0.3 if rnd else 0.1):
                c = np.random.randint(0, 4)
            a[j] = c
            _epoch(s, p, c, j)
        if o[3] > 0:
            continue
        keep[i] = True
        _net(k, y, a, s[USED], sg, o, W, b, z, h, g, q)
        X[i] = z
        for c in range(4):
            s2, y2, a2, o2 = s.copy(), y.copy(), a.copy(), o.copy()
            a2[k] = c
            _epoch(s2, p, c, k)
            for j in range(k + 1, K):
                y2[j] = _true_scan(s2, p, j) + sg * e[j]
                _obs(y2[j], j, o2)
                d = 0
                if o2[3] == 0:
                    d = _choose(j, y2, a2, s2[USED], sg, pen, o2, W, b, z, h, g, q)
                elif not (np.isnan(s2[TR]) and np.isnan(s2[TB])):
                    break
                a2[j] = d
                _epoch(s2, p, d, j)
            G[i, c] = _value(s2, pen)
    return X, G, keep


def gen_job(args):
    path, n, weights, explore, seed, pen = args
    rng = np.random.default_rng(seed)
    bank = np.load(path, mmap_mode="r")
    P = np.asarray(bank[rng.integers(0, len(bank), n)])
    sig = rng.choice([0.05, 0.10, 0.20], n)
    pens = rng.uniform(0, PEN_MAX, n) if pen is None else np.full(n, float(pen))
    W, b = tuple(np.asarray(w, float) for w, _ in weights), tuple(np.asarray(c, float) for _, c in weights)
    X, G, keep = generate(P, sig, pens, W, b, explore, int(rng.integers(1 << 30)))
    return X[keep], (G[keep] - G[keep][:, :1])[:, 1:]


def random_weights(seed=0, hidden=64):
    rng = np.random.default_rng(seed)
    f = lambda i, o: (rng.normal(0, 1 / np.sqrt(i), (o, i)), np.zeros(o))
    return [f(DIM, hidden), f(hidden, hidden), f(hidden, 4)]


def fit(X, D, hidden, epochs, seed, log, lr=2e-3):
    """Least squares on the gains; the gain of 'no course' is fixed at 0."""
    import torch
    torch.manual_seed(seed)
    X, D = torch.as_tensor(X), torch.as_tensor(D) / 20
    val = len(X) // 20
    f = torch.nn.Sequential(torch.nn.Linear(DIM, hidden), torch.nn.Tanh(), torch.nn.Linear(hidden, hidden), torch.nn.Tanh(),
                            torch.nn.Linear(hidden, 3))
    opt, bs = torch.optim.Adam(f.parameters(), lr=lr), 4096
    total, step = epochs * ((len(X) - val) // bs), 0
    for ep in range(epochs):
        for idx in (torch.randperm(len(X) - val) + val).split(bs):
            for gr in opt.param_groups:
                gr["lr"] = lr * max(0.02, 0.5 * (1 + np.cos(np.pi * step / max(total, 1))))
            loss = ((f(X[idx]) - D[idx]) ** 2).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
            step += 1
    with torch.no_grad():
        log(f"  fit n {len(X)} hidden {hidden}: held-out R2 {1 - float(((f(X[:val]) - D[:val]) ** 2).mean() / (D[:val] ** 2).mean()):.4f}")
    w = [(m.weight.detach().numpy().astype(float) * 1.0, m.bias.detach().numpy().astype(float)) for m in f if isinstance(m, torch.nn.Linear)]
    W3, b3 = w[-1]
    w[-1] = (np.vstack([np.zeros(hidden), 20 * W3]), np.r_[0.0, 20 * b3])
    return w


class GainNet:
    """Policy with the interface of trackc_branch_policy.choose; averages the gains of one or more networks."""

    def __init__(self, nets, penalty=5.0):
        self.nets, self.penalty = nets, penalty

    @property
    def weights(self):
        return self.nets[0]

    def gains(self, k, X):
        Z = np.column_stack([ppo.pad(k, X), np.full(len(X), self.penalty / 5, np.float32)])
        return np.mean([ppo.NumpyNet(w).logits(Z) for w in self.nets], 0)

    def choose(self, k, X, n):
        return self.gains(k, X).argmax(1)


def fit_trees(X, D, seed=0, **kw):
    """Boosted trees on the same gains, one set per scan; columns that are constant at a scan are ignored by the trees."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    par = dict(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, min_samples_leaf=400, l2_regularization=10.0)
    par.update(kw)
    out, epoch = [], X[:, 23:23 + K].argmax(1)
    for k in range(K):
        r = epoch == k
        out.append([HistGradientBoostingRegressor(random_state=seed, **par).fit(X[r], D[r, a]) for a in range(3)])
    return out


class GainTrees:
    def __init__(self, trees, penalty=5.0):
        self.trees, self.penalty = trees, penalty

    def gains(self, k, X):
        Z = np.column_stack([ppo.pad(k, X), np.full(len(X), self.penalty / 5, np.float32)])
        return np.column_stack([np.zeros(len(X))] + [m.predict(Z) for m in self.trees[k]])

    def choose(self, k, X, n):
        return self.gains(k, X).argmax(1)


class Mean:
    """Average of the gains of several models."""

    def __init__(self, models):
        self.models = models

    def gains(self, k, X):
        return np.mean([m.gains(k, X) for m in self.models], 0)

    def choose(self, k, X, n):
        return self.gains(k, X).argmax(1)
