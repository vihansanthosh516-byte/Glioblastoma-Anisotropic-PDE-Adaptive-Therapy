"""Track C: branch-trained scan policy. SIMULATION ONLY; every range is an assumption.

Idea. A decision is made at each scan (every 3 cycles): which of the next cycles get a course. For a simulated
training patient the simulator can run EVERY action from the same state with the same noise, then follow the policy
already learned for the later scans. Regressing these paired returns on what a clinician can see (readings so far,
known noise sd, courses given) gives a policy for the partially observed problem. Stages are learned last to first.

The policy sees only scan readings, sigma and its own past actions. It never sees r, m, f0, drift or the world.
Return = min(time to baseline endpoint, time to RANO-like endpoint, 730 d) - penalty * courses ("robust"),
or min(RANO-like time, 730 d) - penalty * courses ("rano").
"""
from __future__ import annotations

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor

import trackc_sim as tc

EVERY = 3
TAU = 730.0
N_EPOCHS = 9                                  # scans at cycles 0, 3, ..., 24; later courses start after 730 d
ACTIONS = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]], bool)
DT_TRAIN = 0.5
LATENT = ("r", "m", "c", "eps", "a_sr", "a_rs", "mu", "nu")


class State:
    """Latent and observed state of a batch of patients at a scan."""

    def __init__(self, scen, noise):
        n = len(scen["r"])
        self.p = {k: np.asarray(scen[k], float).copy() for k in LATENT}
        self.drift = np.asarray(scen["drift"], float).copy()
        self.S, self.R = (1 - scen["f0"]) * scen["B0"], scen["f0"] * scen["B0"]
        self.base0 = self.S + self.R
        self.nadir = self.base0.copy()
        self.sigma = np.asarray(scen["sigma"], float).copy()
        self.noise = noise
        self.tb, self.tr = np.full(n, np.nan), np.full(n, np.nan)
        self.used = np.zeros(n, int)
        self.y = np.full((n, N_EPOCHS), np.nan)
        self.acts = np.full((n, N_EPOCHS), np.nan)
        self.obs = (np.full(n, np.nan), np.full(n, np.nan), np.zeros(n, int), np.zeros(n, bool))

    def take(self, idx):
        new = object.__new__(State)
        new.p = {k: v[idx] for k, v in self.p.items()}
        for k in ("drift", "S", "R", "base0", "nadir", "sigma", "noise", "tb", "tr", "used", "y", "acts"):
            setattr(new, k, getattr(self, k)[idx])
        new.obs = tuple(o[idx] for o in self.obs)
        return new

    def scan(self, k):
        """Scan at epoch k: score the RANO-like event on true burden, then record the noisy reading."""
        B = self.S + self.R
        if k > 0:
            hit = np.isnan(self.tr) & (B >= tc.RANO_FACTOR * np.maximum(self.nadir, tc.RANO_FLOOR * self.base0))
            self.tr[hit] = k * EVERY * tc.CYCLE_DAYS
            self.nadir = np.minimum(self.nadir, B)
        self.y[:, k] = np.log(B) + self.noise[:, k] * self.sigma
        self.obs = tc.update_observed_two_scan_state(self.y[:, k], np.ones(len(B), bool), *self.obs)[:4]

    def step(self, k, a):
        """Apply action index a (one per patient) over the 3 cycles after scan k."""
        self.acts[:, k] = a
        for i in range(EVERY):
            treat = ACTIONS[a, i] & ~self.obs[3] & (self.used < tc.BUDGET)
            self.S, self.R = tc.run_cycle(self.S, self.R, self.p, treat, (k * EVERY + i) * tc.CYCLE_DAYS, DT_TRAIN,
                                          prog_level=tc.PROG_FACTOR * self.base0, ttp=self.tb)
            self.used = self.used + treat
            self.p["m"] = np.where(treat, self.p["m"] * (1 - self.drift), self.p["m"])

    def value(self, objective, penalty):
        t = np.minimum(np.where(np.isnan(self.tr), TAU, self.tr), TAU)
        if objective == "robust":
            t = np.minimum(t, np.where(np.isnan(self.tb), TAU, self.tb))
        return t - penalty * self.used


def features(k, y, acts, used, sigma, obs):
    """Observable summary at epoch k. y, acts: (n, N_EPOCHS) with columns 0..k (y) and 0..k-1 (acts) filled."""
    rel = y[:, :k + 1] - y[:, :1]
    cols = [y[:, 0], sigma, used.astype(float), obs[2].astype(float), y[:, k] - obs[1]]
    cols += [rel[:, i] for i in range(k, 0, -1)]
    cols += [acts[:, i] for i in range(k - 1, -1, -1)]
    if k:
        cols += [rel.min(1), rel[:, k] - rel[:, k - 1]]
    return np.column_stack(cols)


def choose(models, k, X, n):
    if hasattr(models, "choose"):                          # a rival policy with the same interface
        return models.choose(k, X, n)
    if models[k] is None:
        return np.zeros(n, int)
    Q = np.column_stack([np.zeros(n)] + [m.predict(X) for m in models[k]])
    return Q.argmax(1)


def act_state(models, k, st):
    return choose(models, k, features(k, st.y, st.acts, st.used, st.sigma, st.obs), len(st.S))


def branch_job(args):
    """Paired returns of every action at epoch k for one chunk: (features, returns (n, n_actions))."""
    scen, seed, k, models, prefix_models, objective, penalty = args
    rng = np.random.default_rng(seed)
    n = len(scen["r"])
    st = State(scen, rng.standard_normal((n, N_EPOCHS)))
    stop_after = rng.integers(0, N_EPOCHS + 1, n)              # exploration: random front block, then random actions
    explore = rng.random(n) < (1.0 if prefix_models is None else 0.3)
    for j in range(k):
        st.scan(j)
        a = np.where(j < stop_after, 3, 0)
        a = np.where(rng.random(n) < 0.3, rng.integers(0, len(ACTIONS), n), a)
        if prefix_models is not None:
            a = np.where(explore, a, act_state(prefix_models, j, st))
        st.step(j, a)
    st.scan(k)
    live = np.flatnonzero(~st.obs[3])                          # a stopped patient has no decision left
    st = st.take(live)
    X = features(k, st.y, st.acts, st.used, st.sigma, st.obs)
    m = len(live)
    big = st.take(np.tile(np.arange(m), len(ACTIONS)))
    big.step(k, np.repeat(np.arange(len(ACTIONS)), m))
    for j in range(k + 1, N_EPOCHS):
        big.scan(j)
        big.step(j, act_state(models, j, big))
    return X, big.value(objective, penalty).reshape(len(ACTIONS), m).T


def fit_stage(X, G, seed=0, **kw):
    """One regressor per action for the paired gain over 'no course'."""
    par = dict(max_iter=200, learning_rate=0.05, max_leaf_nodes=15, min_samples_leaf=400, l2_regularization=10.0)
    par.update(kw)
    return [HistGradientBoostingRegressor(random_state=seed, **par).fit(X, G[:, a] - G[:, 0])
            for a in range(1, G.shape[1])]


class BranchPolicy:
    """Policy for tc.simulate_two_endpoints. Uses scan readings, sigma and its own past actions only."""
    uses_filter = False

    def __init__(self, models):
        self.models = models

    def reset(self, scen, rng):
        self.sigma = np.asarray(scen["sigma"], float)
        n = len(self.sigma)
        self.y, self.acts = np.full((n, N_EPOCHS), np.nan), np.full((n, N_EPOCHS), np.nan)
        self.used = np.zeros(n, int)
        self.obs = (np.full(n, np.nan), np.full(n, np.nan), np.zeros(n, int), np.zeros(n, bool))
        self.plan = np.zeros(n, int)

    def act(self, j, y):
        k, i = divmod(j, EVERY)
        n = len(self.sigma)
        if k >= N_EPOCHS:
            return np.zeros(n, bool)
        if i == 0:
            if not np.isfinite(y).all():
                raise ValueError("BranchPolicy needs a finite reading at every scheduled scan")
            self.y[:, k] = y
            self.obs = tc.update_observed_two_scan_state(y, np.ones(n, bool), *self.obs)[:4]
            self.plan = choose(self.models, k, features(k, self.y, self.acts, self.used, self.sigma, self.obs), n)
            self.acts[:, k] = self.plan
        return ACTIONS[self.plan, i].copy()

    def advance(self, j, treat):
        self.used = self.used + np.asarray(treat, int)
