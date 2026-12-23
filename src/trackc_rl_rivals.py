"""Track C: published learning methods for adaptive therapy, rebuilt in our simulator. SIMULATION ONLY.

  gallagher  Gallagher et al. 2024 (PMC11148552): advantage actor-critic; the network sees the current tumor size only and has
             an LSTM memory. Architecture as described in PMC13336478 (32, LSTM 64, 128-64-32-16-10). A3C uses parallel workers;
             we use the synchronous version (A2C).
  partial    Partial-cycle adaptive therapy (PMC13336478): the same network trained by PPO; the action is how long to treat.
  robust     Xie et al. 2026 (arXiv 2610.22336): GRU policy on history features, PPO with the published settings, noisy readings,
             and an adversary that shifts the tumor dynamics (32 fixed kernels, radius rho).
  history    The same as robust without the adversary (their "random-perturbation RL").

Changes that favour the rivals or keep the test fair: all get our score as reward, our training worlds, our four actions and more
patients per update than published (2,048 against 512). robust and history also get the scan noise level and the
first reading. These are our own versions; the authors' code was not used.
"""
from __future__ import annotations

import numpy as np
import torch

import trackc_branch_policy as bp

SIZE_ONLY = ("gallagher", "partial")
N_KERNELS, KERNEL_SD = 32, 0.2


def inputs(kind, k, y, acts, sigma):
    """Features at scan k; y, acts are (n, N_EPOCHS) arrays with columns 0..k (y) and 0..k-1 (acts) filled."""
    rel = y[:, k] - y[:, 0]
    if kind in SIZE_ONLY:
        return np.exp(np.minimum(rel, 3))[:, None].astype(np.float32)
    n = len(rel)
    prev = acts[:, k - 1] / 3 if k else np.zeros(n)
    since = np.zeros(n)
    for j in range(1, k):
        since = np.where(acts[:, j] != acts[:, j - 1], 0, since + 1)
    frac = acts[:, :k].sum(1) / (3 * k) if k else np.zeros(n)
    return np.column_stack([rel, prev, np.full(n, k / bp.N_EPOCHS), frac, since / bp.N_EPOCHS, 5 * sigma, y[:, 0] + 1.5]).astype(np.float32)


class Net(torch.nn.Module):
    def __init__(self, kind, out=4):
        super().__init__()
        L = torch.nn.Linear
        if kind in SIZE_ONLY:
            self.inp, self.rnn = torch.nn.Sequential(L(1, 32), torch.nn.ReLU()), torch.nn.LSTM(32, 64, batch_first=True)
            layers, w = [], 64
            for h in (128, 64, 32, 16, 10):
                layers += [L(w, h), torch.nn.ReLU()]
                w = h
            self.body = torch.nn.Sequential(*layers)
        else:
            self.inp, self.rnn = torch.nn.Sequential(L(7, 64), torch.nn.Tanh()), torch.nn.GRU(64, 64, batch_first=True)
            self.body, w = torch.nn.Identity(), 64
        self.pi, self.v = L(w, out), L(w, 1)

    def forward(self, x, h=None):
        z, h = self.rnn(self.inp(x), h)
        z = self.body(z)
        return self.pi(z), self.v(z)[..., 0], h


class RNNPolicy:
    """Trained network with the interface of trackc_branch_policy.choose; the memory is rebuilt from the history."""

    def __init__(self, kind, state):
        self.kind, self.state, self.net = kind, state, None

    def __getstate__(self):
        return dict(kind=self.kind, state=self.state, net=None)

    def choose(self, k, X, n):
        if self.net is None:
            torch.set_num_threads(1)
            self.net = Net(self.kind)
            self.net.load_state_dict({a: torch.as_tensor(v) for a, v in self.state.items()})
        y, acts = np.zeros((n, bp.N_EPOCHS)), np.zeros((n, bp.N_EPOCHS))
        y[:, 0] = X[:, 0]
        for i in range(k):
            y[:, k - i] = X[:, 0] + X[:, 5 + i]
            acts[:, k - 1 - i] = X[:, 5 + k + i]
        x = np.stack([inputs(self.kind, j, y, acts, X[:, 1]) for j in range(k + 1)], 1)
        with torch.no_grad():
            return self.net(torch.as_tensor(x))[0][:, -1].argmax(1).numpy()


def episode(net, kind, scen, rng, penalty, adv=None, kernels=None, rho=0.0):
    n, T = len(scen["r"]), bp.N_EPOCHS
    st = bp.State(scen, rng.standard_normal((n, T)))
    shape = (n, T)
    x, act, lp, val, live, cost = [], np.zeros(shape, int), np.zeros(shape), np.zeros(shape), np.zeros(shape, bool), np.zeros(shape)
    xa, aact, alp, aval = [], np.zeros(shape, int), np.zeros(shape), np.zeros(shape)
    h = ha = None
    r0, base_r = st.p["r"].copy(), st.p["r"]
    gumbel = lambda lo: (lo + rng.gumbel(size=lo.shape)).argmax(1)
    for k in range(T):
        st.scan(k)
        f = inputs(kind, k, st.y, np.nan_to_num(st.acts), st.sigma)
        with torch.no_grad():
            lo, v, h = net(torch.as_tensor(f)[:, None], h)
            lo = torch.log_softmax(lo[:, 0], 1).numpy()
        a = gumbel(lo)
        x.append(f)
        act[:, k], lp[:, k], val[:, k], live[:, k] = a, lo[np.arange(n), a], v[:, 0].numpy(), ~st.obs[3]
        used = st.used.copy()
        if adv is not None:
            with torch.no_grad():
                alo, av, ha = adv(torch.as_tensor(f)[:, None], ha)
                alo = torch.log_softmax(alo[:, 0], 1).numpy()
            c = gumbel(alo)
            aact[:, k], alp[:, k], aval[:, k] = c, alo[np.arange(n), c], av[:, 0].numpy()
            kern = kernels[np.where(rng.random(n) < rho, c, rng.integers(0, len(kernels), n))]
            m0 = st.p["m"].copy()
            st.p["r"], st.p["m"] = r0 * kern[:, 0], m0 * kern[:, 1]
            st.step(k, a)
            st.p["r"], st.p["m"] = r0, st.p["m"] / kern[:, 1]
        else:
            st.step(k, a)
        cost[:, k] = st.used - used
    end = np.minimum(np.minimum(np.where(np.isnan(st.tb), bp.TAU, st.tb), np.where(np.isnan(st.tr), bp.TAU, st.tr)), bp.TAU)
    rew = (np.clip(end[:, None] - 84.0 * np.arange(T), 0, 84) - penalty * cost) / 100
    return np.stack(x, 1), (act, lp, val), (aact, alp, aval), live, rew


def gae(rew, val, lam):
    adv, g = np.zeros_like(rew), 0.0
    for k in range(rew.shape[1] - 1, -1, -1):
        nxt = val[:, k + 1] if k + 1 < rew.shape[1] else 0.0
        g = rew[:, k] + nxt - val[:, k] + lam * g
        adv[:, k] = g
    return adv


def ppo_update(net, opt, x, act, lp, val, rew, live, epochs=4, minibatches=4, entropy=0.01, kl_stop=0.03):
    adv = gae(rew, val, 0.95)
    t = lambda z, d=torch.float32: torch.as_tensor(z, dtype=d)
    X, A, LP, RET, M, AD = t(x), t(act, torch.int64), t(lp), t(adv + val), t(live), t(adv)
    AD = (AD - AD[M > 0].mean()) / (AD[M > 0].std() + 1e-8)
    for _ in range(epochs):
        for idx in torch.randperm(len(X)).chunk(minibatches):
            lo, v, _ = net(X[idx])
            d, m = torch.distributions.Categorical(logits=lo), M[idx]
            lr = d.log_prob(A[idx]) - LP[idx]
            ratio, s = lr.exp(), m.sum()
            loss = (-(torch.min(ratio * AD[idx], ratio.clamp(0.8, 1.2) * AD[idx]) * m).sum()
                    + 0.5 * (((v - RET[idx]) ** 2) * m).sum() - entropy * (d.entropy() * m).sum()) / s
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 0.5)
            opt.step()
        if float((((ratio - 1) - lr) * m).sum().detach() / s) > kl_stop:
            break


def a2c_update(net, opt, x, act, val, rew, live, entropy=0.01):
    ret = np.cumsum(rew[:, ::-1], 1)[:, ::-1].copy()
    for idx in np.array_split(np.random.default_rng(0).permutation(len(x)), 8):      # one pass; 8 small gradient steps
        lo, v, _ = net(torch.as_tensor(x[idx]))
        m, R = torch.as_tensor(live[idx], dtype=torch.float32), torch.as_tensor(ret[idx], dtype=torch.float32)
        d = torch.distributions.Categorical(logits=lo)
        ad = R - v.detach()
        loss = (-(d.log_prob(torch.as_tensor(act[idx])) * ad * m).sum() + 0.5 * ((v - R) ** 2 * m).sum()
                - entropy * (d.entropy() * m).sum()) / m.sum()
        opt.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(net.parameters(), 0.5)
        opt.step()


def train(kind, batch, updates, penalty, rho, seed, log, lr=3e-4, decay=False):
    """batch(update) -> scenarios. Returns the policy after the last update (as in Xie et al.)."""
    torch.manual_seed(seed)
    rng = np.random.default_rng([seed, 5])
    net = Net(kind)
    opt = torch.optim.Adam(net.parameters(), lr=lr)
    adv = kernels = None
    if rho > 0:
        adv = Net(kind, N_KERNELS)
        aopt = torch.optim.Adam(adv.parameters(), lr=3e-4)
        kernels = np.exp(np.random.default_rng([seed, 6]).normal(0, KERNEL_SD, (N_KERNELS, 2)))
    hist = []
    for u in range(updates):
        if decay:
            opt.param_groups[0]["lr"] = lr * max(0.05, 1 - u / updates)
        x, (a, lp, v), (c, clp, cv), live, rew = episode(net, kind, batch(u), rng, penalty, adv, kernels, rho)
        hist.append(100 * rew.sum(1).mean())
        if kind == "gallagher":
            a2c_update(net, opt, x, a, v, rew, live)
        else:
            ppo_update(net, opt, x, a, lp, v, rew, live)
        if adv is not None:
            ppo_update(adv, aopt, x, c, clp, cv, -rew, np.ones_like(live))
        if (u + 1) % 100 == 0:
            log(f"{kind} rho {rho} update {u + 1}: mean return {np.mean(hist[-100:]):.2f}")
    return RNNPolicy(kind, {k: p.detach().numpy().copy() for k, p in net.state_dict().items()})
