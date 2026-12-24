"""Track C: two published temozolomide scheduling methods, rebuilt in our simulator. SIMULATION ONLY.

  houy  Houy and Le Grand 2018 (PLoS One, PMC6019254), "Algorithm H". It plans ONE schedule for a whole population with known
        parameter spread. At each decision time it copies the population four times: dose or no dose now, then either no more
        drug or full-dose continuation (MTD) for N_MC days. It keeps the first action of the best copy. No scan feedback.
        Our changes: the decision step is one 28-day cycle (paper: one day), the population is the 600 selection patients
        of the world (true parameters, as for the best fixed schedule), toxicity is our course budget (12) and course cost,
        and the observed two-scan stop rule is simulated too. objective "log": mean log burden after N_MC cycles (paper);
        objective "utility": our score with continuation to day 730.
  zade  Ebrahimi Zade et al. 2020 (Comput Methods Programs Biomed 193:105443, PMID 32311510): tabular Q-learning with
        an agent that interacts with a virtual tumor; reward = small tumor at the end. Our changes: the reward is our score,
        the state is (scan number, tumor change since the first scan, courses used, scan noise level), the actions are our
        four actions, and it learns on the training practice worlds with noisy scans.

These are our versions from the papers' text; the authors' code was not used.
"""
from __future__ import annotations

import numpy as np
from numba import njit

import trackc_branch_policy as bp
import trackc_planner as pl
import trackc_sim as tc

K = bp.N_EPOCHS
N_CYC = 3 * K                                    # 27 cycles; nothing after day 730 is scored


# ---------------------------------------------------------------- Houy Algorithm H
@njit(cache=True, fastmath=pl.FAST)
def _run_from(st, p, z, sigma, o, c0, first, cont, nmc, pen, objective):
    """Value of one copy of one patient from cycle c0 (scan of c0, if any, already done)."""
    s, o2 = st.copy(), o.copy()
    for c in range(c0, N_CYC):
        if c > c0 and c % 3 == 0:
            k = c // 3
            y = pl._true_scan(s, p, k) + sigma * z[k]
            pl._obs(y, k, o2)
        if objective == 1 and c == c0 + nmc:
            return -np.log(s[pl.S_] + s[pl.R_])
        if c == c0:
            want = first
        elif c < c0 + nmc:
            want = cont
        else:
            want = 0 if objective == 1 else cont
        treat = want == 1 and o2[3] == 0 and s[pl.USED] < tc.BUDGET
        pl._cycle(s, p, treat, c * 28.0)
    if objective == 1:
        return -np.log(s[pl.S_] + s[pl.R_])
    return pl._value(s, pen)


@njit(cache=True, fastmath=pl.FAST)
def houy_mask(P, sigma, Z, pen, nmc, objective):
    """Algorithm H on a population P (n, 9); returns the shared 0/1 schedule over N_CYC cycles."""
    n = len(P)
    st = pl.init_particles(P)
    o = np.zeros((n, 4))
    mask = np.zeros(N_CYC, np.bool_)
    for c in range(N_CYC):
        if c % 3 == 0:
            k = c // 3
            for i in range(n):
                y = pl._true_scan(st[i], P[i], k) + sigma[i] * Z[i, k]
                pl._obs(y, k, o[i])
        best, pick = -1e18, 0
        for first in range(1, -1, -1):           # dose is tried first, so a tie gives 'dose' (argmin order of the paper)
            for cont in range(2):
                v = 0.0
                for i in range(n):
                    v += _run_from(st[i], P[i], Z[i], sigma[i], o[i], c, first, cont, nmc, pen, objective)
                if v > best + 1e-9:
                    best, pick = v, first
        mask[c] = pick == 1
        for i in range(n):
            pl._cycle(st[i], P[i], pick == 1 and o[i, 3] == 0 and st[i, pl.USED] < tc.BUDGET, c * 28.0)
    return mask


def houy_schedule(scen, seed, pen=5.0, nmc=N_CYC, objective="utility"):
    """Full-length 0/1 mask (tc.N_CYCLES) planned on the patients `scen` with fixed scan noise."""
    P = pl.bank(scen)
    sigma = np.asarray(scen["sigma"], float)
    Z = np.random.default_rng(seed).standard_normal((len(P), K + 1))
    m = houy_mask(P, sigma, Z, float(pen), int(nmc), 1 if objective == "log" else 0)
    out = np.zeros(tc.N_CYCLES, bool)
    out[:N_CYC] = m
    return out


# ---------------------------------------------------------------- Zade Q-learning
N_USED, N_SIG = 7, 3


@njit(cache=True)
def _state(k, rel, used, sigma, lo, width, nb):
    rb = min(max(int(np.floor((rel - lo) / width)), 0), nb - 1)
    ub = min(int(used) // 2, N_USED - 1)
    sb = 0 if sigma < 0.075 else (1 if sigma < 0.15 else 2)
    return k, rb, ub, sb


@njit(cache=True, fastmath=pl.FAST)
def q_train(Q, P, sig, Z, U, pen, alpha0, eps0, eps1, lo, width, nb, total, done):
    """Epsilon-greedy episodes (one per row of P), then a backward sweep of one-step Q-learning updates (gamma 1,
    reward only at the end). `done` episodes were run before; the schedules of eps and alpha use done/total."""
    sk = np.empty((K, 4), np.int64)
    acts = np.empty(K, np.int64)
    for i in range(len(P)):
        frac = (done + i) / total
        eps = eps0 + (eps1 - eps0) * frac
        alpha = alpha0 * max(0.05, 1.0 - frac)
        st = pl.init_particles(P[i:i + 1])[0]
        o = np.zeros(4)
        y0, nd = 0.0, 0
        for k in range(K):
            y = pl._true_scan(st, P[i], k) + sig[i] * Z[i, k]
            pl._obs(y, k, o)
            if k == 0:
                y0 = y
            a = 0
            if o[3] == 0:
                k_, rb, ub, sb = _state(k, y - y0, st[pl.USED], sig[i], lo, width, nb)
                if U[i, k] < eps:
                    a = int(U[i, k] / eps * 4) % 4
                else:
                    q = Q[k_, rb, ub, sb]
                    a = int(np.argmax(q))
                sk[nd, 0], sk[nd, 1], sk[nd, 2], sk[nd, 3] = k_, rb, ub, sb
                acts[nd] = a
                nd += 1
            pl._epoch(st, P[i], a, k)
        R = pl._value(st, pen) / 100.0
        for t in range(nd - 1, -1, -1):
            if t == nd - 1:
                target = R
            else:
                target = Q[sk[t + 1, 0], sk[t + 1, 1], sk[t + 1, 2], sk[t + 1, 3]].max()
            a = acts[t]
            q = Q[sk[t, 0], sk[t, 1], sk[t, 2], sk[t, 3], a]
            Q[sk[t, 0], sk[t, 1], sk[t, 2], sk[t, 3], a] = q + alpha * (target - q)
    return Q


class QPolicy:
    """Trained Q table with the interface of trackc_branch_policy.choose (features of bp.features)."""

    def __init__(self, Q, lo, width):
        self.Q, self.lo, self.width = Q, float(lo), float(width)

    def choose(self, k, X, n):
        rel = X[:, 5] if k > 0 else np.zeros(n)
        nb = self.Q.shape[1]
        rb = np.clip(np.floor((rel - self.lo) / self.width).astype(int), 0, nb - 1)
        ub = np.minimum(X[:, 2].astype(int) // 2, N_USED - 1)
        sb = np.where(X[:, 1] < 0.075, 0, np.where(X[:, 1] < 0.15, 1, 2))
        return self.Q[k, rb, ub, sb].argmax(1)


def q_learn(bank, rng, episodes, pen=5.0, alpha=0.1, eps0=1.0, eps1=0.05, lo=-2.0, width=0.25, nb=12, chunk=200_000, log=None):
    """Tabular Q-learning on random rows of the parameter bank (n, 9); scan noise sd drawn as for the other rivals."""
    Q = np.zeros((K, nb, N_USED, N_SIG, 4))
    done = 0
    while done < episodes:
        m = min(chunk, episodes - done)
        P = np.asarray(bank[np.sort(rng.integers(0, len(bank), m))], float)
        sig = rng.choice([0.05, 0.10, 0.20], m)
        q_train(Q, P, sig, rng.standard_normal((m, K)), rng.random((m, K)), float(pen), float(alpha), float(eps0),
                float(eps1), float(lo), float(width), int(nb), float(episodes), float(done))
        done += m
        if log:
            log(f"zade {done}/{episodes} episodes")
    return QPolicy(Q, lo, width)
