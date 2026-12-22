"""Track C rival: a deep reinforcement learning policy (PPO) in the style of published adaptive-therapy work.
SIMULATION ONLY. Published examples learn a dosing network by trial and error on virtual patients (e.g. PMC11148552).
This is our own PPO version of that idea, not a copy of their code. It gets the same training worlds, the same
observations and the same four actions as the branch-trained policy, but learns from one action per state.
"""
from __future__ import annotations

import numpy as np

import trackc_branch_policy as bp

DIM = 32


def pad(k, X):
    """Fixed-length input: 5 base values, 8 relative readings, 8 past actions, 2 trend values, epoch one-hot."""
    Z = np.zeros((len(X), DIM), np.float32)
    Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3], Z[:, 4] = X[:, 0] + 1.5, 5 * X[:, 1], X[:, 2] / 6, X[:, 3], X[:, 4]
    if k:
        Z[:, 5:5 + k] = X[:, 5:5 + k]
        Z[:, 13:13 + k] = X[:, 5 + k:5 + 2 * k] / 3
        Z[:, 21:23] = X[:, 5 + 2 * k:7 + 2 * k]
    Z[:, 23 + k] = 1.0
    return Z


class NumpyNet:
    """Policy network weights for workers: tanh MLP, argmax action at test time."""

    def __init__(self, weights):
        self.weights = weights

    def logits(self, Z):
        h = Z
        for i, (W, b) in enumerate(self.weights):
            h = h @ W.T + b
            if i < len(self.weights) - 1:
                h = np.tanh(h)
        return h

    def choose(self, k, X, n):
        return self.logits(pad(k, X)).argmax(1)


def rollout(args):
    """One episode per patient with sampled actions: (inputs, actions, log-probabilities, return to go)."""
    scen, seed, net, objective, penalty = args
    rng = np.random.default_rng(seed)
    n = len(scen["r"])
    st = bp.State(scen, rng.standard_normal((n, bp.N_EPOCHS)))
    rec = []
    for k in range(bp.N_EPOCHS):
        st.scan(k)
        Z = pad(k, bp.features(k, st.y, st.acts, st.used, st.sigma, st.obs))
        lo = net.logits(Z)
        lp = lo - np.log(np.exp(lo - lo.max(1, keepdims=True)).sum(1, keepdims=True)) - lo.max(1, keepdims=True)
        a = (lp + rng.gumbel(size=lp.shape)).argmax(1)
        live = ~st.obs[3]
        rec.append((Z, a, lp[np.arange(n), a], live, st.used.copy()))
        st.step(k, a)
    v = st.value(objective, penalty)
    out = [(Z[l], a[l], lp[l], (v + penalty * u)[l]) for Z, a, lp, l, u in rec]
    return [np.concatenate(c) for c in zip(*out)]


def train(batches, ex, objective, penalty, updates, log, seed=0):
    """batches(update, worker) -> scenarios. PPO, clip 0.2, Monte Carlo returns, entropy bonus falling to zero."""
    import torch
    torch.manual_seed(seed)
    torch.set_num_threads(4)

    def mlp(out):
        return torch.nn.Sequential(torch.nn.Linear(DIM, 64), torch.nn.Tanh(), torch.nn.Linear(64, 64), torch.nn.Tanh(),
                                   torch.nn.Linear(64, out))
    pi, vf = mlp(len(bp.ACTIONS)), mlp(1)
    opt = torch.optim.Adam([*pi.parameters(), *vf.parameters()], lr=1e-3)

    def export():
        return NumpyNet([(m.weight.detach().numpy().astype(np.float32).copy(), m.bias.detach().numpy().copy())
                         for m in pi if isinstance(m, torch.nn.Linear)])
    for u in range(updates):
        frac = 1 - u / updates
        for g in opt.param_groups:
            g["lr"] = 1e-3 * max(frac, 0.05)
        jobs = [(scen, [seed, 77, u, c], export(), objective, penalty) for c, scen in enumerate(batches(u))]
        Z, a, lp, G = (torch.as_tensor(np.concatenate(c)) for c in zip(*ex.map(rollout, jobs)))
        G = (G.float() - 150) / 100
        with torch.no_grad():
            adv = G - vf(Z)[:, 0]
            adv = (adv - adv.mean()) / adv.std()
        for _ in range(6):
            for idx in torch.randperm(len(Z)).split(2048):
                d = torch.distributions.Categorical(logits=pi(Z[idx]))
                ratio = (d.log_prob(a[idx]) - lp[idx]).exp()
                loss = (-torch.min(ratio * adv[idx], ratio.clamp(0.8, 1.2) * adv[idx]).mean()
                        + ((vf(Z[idx])[:, 0] - G[idx]) ** 2).mean() - 0.02 * frac * d.entropy().mean())
                opt.zero_grad()
                loss.backward()
                opt.step()
        if u % 20 == 0 or u == updates - 1:
            log(f"ppo update {u}: n decisions {len(Z)}, mean return at scan 0 {100 * G[Z[:, 23] == 1].mean() + 150:.1f}")
    return export()
