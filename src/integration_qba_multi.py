"""Multi-caller latent-class QBA (Integration v6 candidate).

Latent true CDKN2A label X. J callers W_j, each with its own unknown Se_j/Sp_j (estimated, weak
logit-normal prior centred at 0.9, sd 1). Optional shared-error term: a latent 'artefact' flag that
flips ALL callers together with probability rho (callers share raw data). Outcome: piecewise-exponential
hazard with false early progression (PsP, p_fp assumed) as in integration_qba_correct._Problem.
Prior art: Larsen 2004 (multi-indicator latent class + survival, no outcome error); Egami & Shin 2026
(multiple imperfect labels, conditional independence). New part tested here: joint with PsP outcome error
and a shared-error term. Unverified until benchmarked.
Parameter order: beta, gamma(q), loglam(k), phi(2J [+1 if shared]), alpha(1+q)."""
import numpy as np
from scipy.special import expit, log_expit

from integration_qba_correct import BiasParams, _Problem

PRIOR_MU, PRIOR_SD = np.log(0.9 / 0.1), 1.0
RHO_MU, RHO_SD = np.log(0.05 / 0.95), 1.0


class MultiProblem(_Problem):
    def __init__(self, time, event, W, z, mgmt, p_fp, onset_shares, n_pieces=6, shared=True):
        W = np.asarray(W, float)
        maj = (W.mean(axis=1) > 0.5).astype(float)
        super().__init__(time, event, maj, z, mgmt, BiasParams(se=0.9, sp=0.9, p_fp=p_fp, onset_shares=onset_shares),
                         n_pieces)
        self.W, self.J, self.shared = W, W.shape[1], shared
        self.nphi = 2 * self.J + (1 if shared else 0)
        self.n_par = 1 + self.q + self.k + self.nphi + 1 + self.q

    def unpack(self, th):
        q, k, m = self.q, self.k, self.nphi
        return th[0], th[1:1 + q], th[1 + q:1 + q + k], th[1 + q + k:1 + q + k + m], th[1 + q + k + m:]

    def label_terms(self, phi):
        """log P(W_i | x) for x in 0,1 and its gradient wrt phi (n, nphi)."""
        J, W = self.J, self.W
        se, sp = expit(phi[:J]), expit(phi[J:2 * J])
        l1 = W @ np.log(se) + (1 - W) @ np.log1p(-se)
        l0 = W @ np.log1p(-sp) + (1 - W) @ np.log(sp)
        g1 = np.zeros((len(W), self.nphi)); g0 = np.zeros((len(W), self.nphi))
        g1[:, :J] = W - se
        g0[:, J:2 * J] = (1 - W) - sp
        if not self.shared:
            return {1: l1, 0: l0}, {1: g1, 0: g0}
        rho = expit(phi[-1])
        # shared artefact: all callers report the opposite class together
        all1, all0 = (W == 1).all(axis=1), (W == 0).all(axis=1)
        out, grads = {}, {}
        for x, lx, gx, flip_ok in ((1, l1, g1, all0), (0, l0, g0, all1)):
            a = np.log1p(-rho) + lx
            b = np.where(flip_ok, np.log(rho), -np.inf)
            tot = np.logaddexp(a, b)
            wa = np.exp(a - tot)
            g = gx * wa[:, None]
            g[:, -1] = -rho * wa + (1 - rho) * (1 - wa)
            out[x], grads[x] = tot, g
        return out, grads

    def nll_grad(self, th, per_subject=False):
        beta, gamma, loglam, phi, alpha = self.unpack(th)
        lm, lmg = self.label_terms(phi)
        lam = np.exp(loglam)
        zg = self.z @ gamma if self.q else np.zeros(len(self.t))
        base = self.expo @ lam
        lam_i = lam[self.piece]
        a_lin = self.zi @ alpha
        log_pi = {1: log_expit(a_lin), 0: log_expit(-a_lin)}
        log_a, h_cum, r = {}, {}, {}
        for x in (0, 1):
            e = np.exp(beta * x + zg)
            hc, h = e * base, e * lam_i
            term = h * self.s_u[x] + self.pg[x]
            ll_x = -hc + np.where(self.d, np.log(np.maximum(term, 1e-300)), np.log(np.maximum(self.s_u[x], 1e-300)))
            r[x] = np.where(self.d, h * self.s_u[x] / np.maximum(term, 1e-300), 0.0)
            h_cum[x] = hc
            log_a[x] = log_pi[x] + lm[x] + ll_x
        ll = np.logaddexp(log_a[0], log_a[1])
        w1 = np.exp(log_a[1] - ll)
        w = {0: 1.0 - w1, 1: w1}
        common = {x: -h_cum[x] + r[x] for x in (0, 1)}
        neg_e_sum = -(w[0] * np.exp(zg) + w[1] * np.exp(beta + zg))
        mu = np.r_[np.full(2 * self.J, PRIOR_MU), [RHO_MU] if self.shared else []]
        sd = np.r_[np.full(2 * self.J, PRIOR_SD), [RHO_SD] if self.shared else []]
        g_beta = np.sum(w[1] * common[1])
        g_gamma = self.z.T @ (w[0] * common[0] + w[1] * common[1]) if self.q else np.zeros(0)
        g_loglam = lam * (self.expo.T @ neg_e_sum) + self.onehot.T @ (w[0] * r[0] + w[1] * r[1])
        g_phi = (w[0][:, None] * lmg[0] + w[1][:, None] * lmg[1]).sum(axis=0) - (phi - mu) / sd ** 2
        g_alpha = self.zi.T @ (w1 - expit(a_lin))
        val = ll.sum() - 0.5 * np.sum(((phi - mu) / sd) ** 2)
        return -float(val), -np.r_[g_beta, g_gamma, g_loglam, g_phi, g_alpha]

    def start(self):
        th = super().start()
        q, k = self.q, self.k
        phi = np.r_[np.full(2 * self.J, PRIOR_MU), [RHO_MU] if self.shared else []]
        return np.r_[th[:1 + q + k], phi, th[1 + q + k:]]
