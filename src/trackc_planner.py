"""Track C planners that think ahead at each scan. SIMULATION ONLY; every range is an assumption.

Both planners keep a belief: many simulated patients ("particles") drawn from the TRAINING worlds, weighted by how well
they fit this patient's readings so far. They never see the patient's true parameters or the test world.

  pomcp    published comparator: partially observable Monte Carlo planning (tree search with random rollouts). It is the
           algorithm that de Saporta et al. (arXiv 2401.03972) use for cancer follow-up. Our own implementation.
  rollout  our controller: every action is tried on the same believed patients with the same noise, and the learned
           policy decides at all later scans. The learned gain and the simulated gain are averaged by precision.
"""
from __future__ import annotations

import numpy as np
from numba import njit

import trackc_branch_policy as bp
import trackc_sim as tc

KEYS = ("r", "m", "c", "eps", "mu", "nu", "drift", "B0", "f0")
K = bp.N_EPOCHS
FAST = {"reassoc", "contract", "arcp", "nsz"}             # not nnan or ninf: NaN means 'no event yet'
DT_ON, N_ON, DT_OFF, N_OFF = 0.5, 10, 1.0, 23             # planner step; the scored simulator keeps its own step
LOG_RANO, LOG_FLOOR = float(np.log(tc.RANO_FACTOR)), float(np.log(tc.RANO_FLOOR))
# particle state columns
S_, R_, M_, NAD, TB, TR, USED = range(7)


def bank(scen):
    return np.column_stack([np.asarray(scen[k], float) for k in KEYS])


@njit(cache=True, fastmath=FAST)
def _rk4(S, R, r, k, rc, ek, mu, nu, h):
    def f(s, x):
        b = 1.0 - s - x
        flux = nu * x - mu * s
        return r * s * b - k * s + flux, rc * x * b - ek * x - flux
    a1, b1 = f(S, R)
    a2, b2 = f(S + 0.5 * h * a1, R + 0.5 * h * b1)
    a3, b3 = f(S + 0.5 * h * a2, R + 0.5 * h * b2)
    a4, b4 = f(S + h * a3, R + h * b3)
    return S + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4), R + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)


@njit(cache=True, fastmath=FAST)
def _cycle(st, p, treat, t0):
    """One 28-day cycle for one particle; the baseline event time is interpolated inside a step."""
    S, R, m = st[S_], st[R_], st[M_]
    r, c, eps, mu, nu = p[0], p[2], p[3], p[4], p[5]
    lev, t, rc = tc.PROG_FACTOR * p[7], t0, r * (1 - c)
    for part in range(2):
        on = part == 0 and treat
        n, h = (N_ON, DT_ON) if part == 0 else (N_OFF, DT_OFF)
        k = m * r if on else 0.0
        ek, mu1, nu1 = eps * k, (mu if on else 0.0), (0.0 if on else nu)
        for _ in range(n):
            S1, R1 = _rk4(S, R, r, k, rc, ek, mu1, nu1, h)
            if np.isnan(st[TB]) and S1 + R1 >= lev:
                b0 = S + R
                st[TB] = t + h * (lev - b0) / max(S1 + R1 - b0, 1e-12) if b0 < lev else t
            S, R, t = S1, R1, t + h
    st[S_], st[R_] = S, R
    if treat:
        st[M_] = m * (1 - p[6])
        st[USED] += 1


@njit(cache=True, fastmath=FAST)
def _true_scan(st, p, k):
    B = st[S_] + st[R_]
    if k > 0:
        if np.isnan(st[TR]) and B >= tc.RANO_FACTOR * max(st[NAD], tc.RANO_FLOOR * p[7]):
            st[TR] = k * 84.0
        st[NAD] = min(st[NAD], B)
    return np.log(B)


@njit(cache=True, fastmath=FAST)
def _epoch(st, p, a, k):
    for i in range(3):
        _cycle(st, p, i < a and st[USED] < tc.BUDGET, (3 * k + i) * 28.0)


@njit(cache=True, fastmath=FAST)
def _value(st, pen):
    t = 730.0
    if st[TR] < t:
        t = st[TR]
    if st[TB] < t:
        t = st[TB]
    return t - pen * st[USED]


@njit(cache=True, fastmath=FAST)
def _obs(y, k, o):
    """Observed two-scan stop rule. o = [baseline, nadir, count, stopped]."""
    if o[3] > 0:
        return
    if k == 0:
        o[0] = o[1] = y
    elif y >= LOG_RANO + max(o[1], o[0] + LOG_FLOOR):
        o[2] += 1
        if o[2] >= 2:
            o[3] = 1
    else:
        o[2] = 0
        o[1] = min(o[1], y)


@njit(cache=True, fastmath=FAST)
def _net(k, ys, acts, used, sigma, o, W, b, z, h, g, q):
    """Learned gains (days) of 0..3 courses. Same inputs as trackc_ppo_baseline.pad."""
    z[:] = 0.0
    z[0], z[1], z[2], z[3], z[4] = ys[0] + 1.5, 5 * sigma, used / 6, o[2], ys[k] - o[1]
    if k > 0:
        lo = 1e9
        for i in range(k):
            v = ys[k - i] - ys[0]
            z[5 + i] = v
            z[13 + i] = acts[k - 1 - i] / 3
            lo = min(lo, v)
        z[21], z[22] = min(lo, 0.0), ys[k] - ys[k - 1]
    z[23 + k] = 1.0
    for i in range(h.shape[0]):
        s = b[0][i]
        for j in range(z.shape[0]):
            s += W[0][i, j] * z[j]
        h[i] = np.tanh(s)
    for i in range(g.shape[0]):
        s = b[1][i]
        for j in range(h.shape[0]):
            s += W[1][i, j] * h[j]
        g[i] = np.tanh(s)
    for i in range(4):
        s = b[2][i]
        for j in range(g.shape[0]):
            s += W[2][i, j] * g[j]
        q[i] = s


@njit(cache=True)
def init_particles(P):
    st = np.zeros((len(P), 7))
    for i in range(len(P)):
        B0, f0 = P[i, 7], P[i, 8]
        st[i, S_], st[i, R_], st[i, M_], st[i, NAD] = (1 - f0) * B0, f0 * B0, P[i, 1], B0
        st[i, TB] = st[i, TR] = np.nan
    return st


@njit(cache=True, fastmath=FAST)
def weigh(st, P, logw, k, y, sigma):
    for i in range(len(P)):
        logw[i] -= 0.5 * ((y - _true_scan(st[i], P[i], k)) / sigma) ** 2


@njit(cache=True, fastmath=FAST)
def advance(st, P, a, k):
    for i in range(len(P)):
        _epoch(st[i], P[i], a, k)


@njit(cache=True)
def pick(logw, n, u):
    """Systematic sample of particle indices, and the effective sample size."""
    w = np.exp(logw - logw.max())
    w /= w.sum()
    cw, out, j = np.cumsum(w), np.empty(n, np.int64), 0
    for i in range(n):
        while j < len(w) - 1 and cw[j] < (i + u) / n:
            j += 1
        out[i] = j
    return out, 1.0 / (w ** 2).sum()


@njit(cache=True, fastmath=FAST)
def rollout_gains(st, P, idx, Z, k, ys, acts, sigma, o, W, b, pen):
    """Return of each action for the same believed patients and noise: (len(idx), 4)."""
    G = np.empty((len(idx), 4))
    z, h, g, q = np.empty(W[0].shape[1]), np.empty(W[0].shape[0]), np.empty(W[1].shape[0]), np.empty(4)
    for n in range(len(idx)):
        i = idx[n]
        for a in range(4):
            s, y2, a2, o2 = st[i].copy(), ys.copy(), acts.copy(), o.copy()
            a2[k] = a
            _epoch(s, P[i], a, k)
            for j in range(k + 1, K):
                y2[j] = _true_scan(s, P[i], j) + sigma * Z[n, j]
                _obs(y2[j], j, o2)
                c = 0
                if o2[3] == 0:
                    _net(j, y2, a2, s[USED], sigma, o2, W, b, z, h, g, q)
                    c = int(np.argmax(q))
                elif not (np.isnan(s[TR]) and np.isnan(s[TB])):
                    break                                   # no more treatment and the event has happened
                a2[j] = c
                _epoch(s, P[i], c, j)
            G[n, a] = _value(s, pen)
    return G


@njit(cache=True, fastmath=FAST)
def pomcp(st, P, idx, k, sigma, o, pen, ucb, width, seed):
    """Tree search over (action, binned reading) histories; random rollouts below the tree. Returns root values, visits."""
    np.random.seed(seed)
    nb, n_sim = 24, len(idx)
    child = np.full((n_sim + 2, 4, nb), -1, np.int32)
    N, Q = np.zeros((n_sim + 2, 4)), np.zeros((n_sim + 2, 4))
    size = 1
    path_n, path_a = np.empty(K, np.int64), np.empty(K, np.int64)
    for n in range(n_sim):
        i = idx[n]
        s, o2, node, depth = st[i].copy(), o.copy(), 0, 0
        for j in range(k, K):
            a = 0
            if o2[3] == 0:
                if node >= 0:
                    tot, best = N[node].sum(), -1e18
                    for c in range(4):
                        v = 1e17 + np.random.random() if N[node, c] == 0 else Q[node, c] + ucb * np.sqrt(np.log(tot) / N[node, c])
                        if v > best:
                            best, a = v, c
                    path_n[depth], path_a[depth] = node, a
                    depth += 1
                else:
                    a = np.random.randint(0, 4)
            elif not (np.isnan(s[TR]) and np.isnan(s[TB])):
                break
            _epoch(s, P[i], a, j)
            if j + 1 < K:
                y = _true_scan(s, P[i], j + 1) + sigma * np.random.standard_normal()
                if node >= 0 and o2[3] == 0:
                    bn = min(max(int((y - o[0]) / width) + nb // 2, 0), nb - 1)
                    nx = child[node, a, bn]
                    if nx < 0 and N[node, a] > 0 and size < n_sim + 2:
                        child[node, a, bn] = size
                        size += 1
                    node = nx
                else:
                    node = -1
                _obs(y, j + 1, o2)
        v = _value(s, pen)
        for d in range(depth):
            u, a = path_n[d], path_a[d]
            N[u, a] += 1
            Q[u, a] += (v - Q[u, a]) / N[u, a]
    return Q[0].copy(), N[0].copy()


class Planner:
    """Policy for tc.simulate_two_endpoints. mode 'rollout' (ours) or 'pomcp' (published comparator)."""
    uses_filter = False

    def __init__(self, prior, mode, weights=None, n_particles=4000, n_sim=400, penalty=5.0, prior_sd=0.0, ucb=60.0,
                 width=0.25, seed=0):
        self.prior, self.mode, self.n_particles, self.n_sim, self.penalty = prior, mode, n_particles, n_sim, penalty
        self.prior_sd, self.ucb, self.width, self.seed = prior_sd, ucb, width, seed
        if weights is not None:
            self.W = tuple(np.asarray(w, float) for w, _ in weights)
            self.b = tuple(np.asarray(b, float) for _, b in weights)

    def reset(self, scen, rng):
        self.sigma = np.asarray(scen["sigma"], float)
        n = len(self.sigma)
        self.rng = np.random.default_rng([self.seed, 1])
        self.P = [self.prior[self.rng.integers(0, len(self.prior), self.n_particles)] for _ in range(n)]
        self.st = [init_particles(p) for p in self.P]
        self.logw = np.zeros((n, self.n_particles))
        self.ys, self.acts = np.zeros((n, K)), np.zeros((n, K))
        self.o = np.zeros((n, 4))
        self.used, self.plan, self.ess = np.zeros(n), np.zeros(n, int), []

    def decide(self, i, k):
        idx, ess = pick(self.logw[i], self.n_sim, self.rng.random())
        self.ess.append((k, ess))
        if self.mode == "pomcp":
            self.rng.shuffle(idx)
            q, _ = pomcp(self.st[i], self.P[i], idx, k, self.sigma[i], self.o[i], self.penalty, self.ucb, self.width,
                         int(self.rng.integers(1 << 30)))
            return int(q.argmax())
        Z = self.rng.standard_normal((self.n_sim, K))
        G = rollout_gains(self.st[i], self.P[i], idx, Z, k, self.ys[i], self.acts[i], self.sigma[i], self.o[i], self.W,
                          self.b, self.penalty)
        D = G - G[:, :1]
        gain = D.mean(0)
        if self.prior_sd > 0:                               # average with the learned gains, weighted by precision
            q = np.empty(4)
            _net(k, self.ys[i], self.acts[i], self.used[i], self.sigma[i], self.o[i], self.W, self.b,
                 np.empty(self.W[0].shape[1]), np.empty(self.W[0].shape[0]), np.empty(self.W[1].shape[0]), q)
            var = D.var(0) / min(ess, self.n_sim) + 1e-9
            gain = (gain / var + (q - q[0]) / self.prior_sd ** 2) / (1 / var + 1 / self.prior_sd ** 2)
        return int(gain.argmax())

    def act(self, j, y):
        k, step = divmod(j, bp.EVERY)
        n = len(self.sigma)
        if k >= K:
            return np.zeros(n, bool)
        if step == 0:
            for i in range(n):
                self.plan[i] = 0
                if self.o[i, 3] > 0:
                    continue
                self.ys[i, k] = y[i]
                _obs(y[i], k, self.o[i])
                if self.o[i, 3] > 0:
                    continue
                weigh(self.st[i], self.P[i], self.logw[i], k, y[i], self.sigma[i])
                self.plan[i] = self.decide(i, k)
                self.acts[i, k] = self.plan[i]
                advance(self.st[i], self.P[i], int(self.plan[i]), k)
        return step < self.plan

    def advance(self, j, treat):
        self.used = self.used + np.asarray(treat, int)
