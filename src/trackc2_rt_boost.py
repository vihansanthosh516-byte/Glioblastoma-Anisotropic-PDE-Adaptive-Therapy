"""Track C2: radiotherapy + hypoxia-targeted boost, and the value of the imaging signal that guides it.

SIMULATION ONLY. Every range below is an ASSUMPTION, not a patient measurement. Separate from the frozen
Track C code (src/trackc_sim.py is not touched).

Model per virtual patient (tumor burden as a fraction of capacity K = 1), four compartments:
  oxygen state  n (normoxic) / h (hypoxic)  x  drug state  S (TMZ-sensitive) / R (TMZ-resistant)
Growth: logistic on total burden B; hypoxic cells grow at g * r. Reoxygenation: hypoxic share relaxes to
its set point f_h at rate kappa (cells move between n and h, drug state kept).
Radiotherapy (Chung group form, linear-quadratic, alpha/beta = 10 Gy): each fraction multiplies a
compartment by exp(-(a d + b d^2)); hypoxic cells use a / OER and b / OER^2.
Schedule (Stupp): 30 fractions on weekdays over 6 weeks, concurrent daily TMZ (kill k_c on S, eps * k_c on R),
then 6 adjuvant TMZ courses (5 days every 28 days, kill k = m r on S, eps k on R) starting day 70.
Endpoint: days from RT start until true burden >= 1.2 x baseline (horizon 1,456 days).

Dose arms (per fraction; boost dose 2.5 Gy = 75 Gy / 30 fx, the NRG BN001 escalation level):
  standard      2.0 Gy everywhere
  uniform_esc   d_u everywhere, d_u = 2 + v (2.5 - 2): same integral dose as a boost to volume v
  oracle_boost  2.5 Gy to the true hypoxic cells, 2.0 elsewhere (upper bound, descriptive)
  image_boost   2.5 Gy to the imaging-positive volume v. The image finds a fraction q of hypoxic cells;
                the rest of v falls on normoxic cells (q from signal reliability, below)
  reliab_boost  NEW: per patient, the boost is split between the imaging-positive volume and a uniform
                rise so that integral dose stays equal; the targeted share w = lower credible bound of
                targeting gain from the measured reliability box (EARF-style). w in [0, 1].

Signal reliability: the imaging hypoxia map is a noisy score with correlation rho to the true hypoxic
state. The boosted volume v (= true hypoxic fraction f_h, the plan aims at that size) takes the top-v
spots of the score; q = P(hypoxic | boosted) from a bivariate-normal threshold model.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import multivariate_normal, norm

PROJECT_ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = PROJECT_ROOT / "output" / "trackc2_rt_boost"

DT = 0.25
HORIZON = 1456
PROG = 1.2
D_STD, D_BOOST = 2.0, 2.5
AB = 10.0
RT_DAYS = [w * 7 + d for w in range(6) for d in range(5)]          # 30 weekday fractions
ADJ_START, ADJ_N, ADJ_CYCLE = 70, 6, 28

# ASSUMED ranges (sampled per patient)
RANGES = {
    "r": (0.005, 0.05, "log"),        # day^-1
    "g": (0.3, 0.8, "lin"),           # hypoxic growth factor
    "alpha": (0.02, 0.08, "lin"),     # Gy^-1, normoxic
    "oer": (1.5, 3.0, "lin"),
    "f_h": (0.1, 0.4, "lin"),         # hypoxic share set point
    "kappa": (0.02, 0.2, "log"),      # reoxygenation rate day^-1
    "m": (6.0, 20.0, "log"),          # adjuvant TMZ kill / r
    "kc": (0.005, 0.03, "log"),       # concurrent TMZ daily kill
    "eps": (0.0, 0.2, "lin"),
    "f_r": (0.001, 0.1, "log"),       # TMZ-resistant share
    "B0": (0.05, 0.5, "lin"),
}
ARMS = ("standard", "uniform_esc", "oracle_boost", "image_boost", "reliab_boost")


def sample(n, rng, ranges=RANGES):
    p = {}
    for k, (lo, hi, sc) in ranges.items():
        u = rng.random(n)
        p[k] = np.exp(np.log(lo) + u * (np.log(hi) - np.log(lo))) if sc == "log" else lo + u * (hi - lo)
    return p


def hit_fraction(rho, v):
    """q = P(true hypoxic | in top-v of score) when the true hypoxic share is v and corr(score, latent) = rho."""
    rho = np.clip(np.asarray(rho, float), -0.999, 0.999)
    v = np.asarray(v, float)
    t = norm.ppf(1 - v)
    out = np.empty(np.broadcast(rho, v).shape)
    for i, (r_, t_, v_) in enumerate(zip(np.broadcast_to(rho, out.shape).ravel(),
                                         np.broadcast_to(t, out.shape).ravel(),
                                         np.broadcast_to(v, out.shape).ravel())):
        joint = 1 - 2 * norm.cdf(t_) + multivariate_normal(mean=[0, 0], cov=[[1, r_], [r_, 1]]).cdf([t_, t_])
        out.flat[i] = joint / v_
    return out


def lq(d, a, oer=1.0):
    a_e, b_e = a / oer, (a / AB) / oer ** 2
    return np.exp(-(a_e * d + b_e * d * d))


def doses(arm, p, q, w):
    """Per-fraction dose to (normoxic, hypoxic) cells, as arrays per patient."""
    v = p["f_h"]
    n = len(v)
    one = np.ones(n)
    du = D_STD + v * (D_BOOST - D_STD)
    if arm == "standard":
        return D_STD * one, D_STD * one
    if arm == "uniform_esc":
        return du, du
    if arm == "oracle_boost":
        return D_STD * one, D_BOOST * one
    # image-guided: hypoxic cells get boost with prob q; normoxic cells inside v get boost with prob
    # (1-q) v / (1-v). Survival is averaged over the two dose levels within each oxygen class.
    if arm == "image_boost":
        wt = one
    elif arm == "reliab_boost":
        wt = w
    else:
        raise ValueError(arm)
    base = D_STD + (1 - wt) * v * (D_BOOST - D_STD)          # uniform part keeps integral dose equal
    top = base + wt * (D_BOOST - D_STD)
    p_h = q
    p_n = np.clip((1 - q) * v / (1 - v), 0, 1)
    return (base, top, p_n), (base, top, p_h)


def rt_factor(dose_spec, a, oer):
    if isinstance(dose_spec, tuple):
        base, top, pb = dose_spec
        return pb * lq(top, a, oer) + (1 - pb) * lq(base, a, oer)
    return lq(dose_spec, a, oer)


def simulate(p, arm, q=None, w=None):
    n = len(p["r"])
    q = np.ones(n) if q is None else q
    w = np.ones(n) if w is None else w
    B0, fh, fr = p["B0"], p["f_h"], p["f_r"]
    x = np.stack([B0 * (1 - fh) * (1 - fr), B0 * fh * (1 - fr), B0 * (1 - fh) * fr, B0 * fh * fr])  # nS hS nR hR
    dn, dh = doses(arm, p, q, w)
    fac_n = rt_factor(dn, p["alpha"], 1.0)
    fac_h = rt_factor(dh, p["alpha"], p["oer"])
    k = p["m"] * p["r"]
    t_prog = np.full(n, float(HORIZON))
    done = np.zeros(n, bool)
    rt_set = set(RT_DAYS)
    adj_on = set(ADJ_START + c * ADJ_CYCLE + d for c in range(ADJ_N) for d in range(5))
    steps = int(1 / DT)

    def rhs(x, u_conc, u_adj):
        B = x.sum(0)
        grow = 1 - B
        nS, hS, nR, hR = x
        H = hS + hR
        flow = p["kappa"] * (fh * B - H)                        # >0 moves n -> h
        sh_S = np.where(B > 0, (nS + hS) / np.maximum(B, 1e-12), 0)
        kill = u_conc * p["kc"] + u_adj * k
        d = np.empty_like(x)
        d[0] = p["r"] * nS * grow - kill * nS - flow * sh_S
        d[1] = p["g"] * p["r"] * hS * grow - kill * hS + flow * sh_S
        d[2] = p["r"] * nR * grow - p["eps"] * kill * nR - flow * (1 - sh_S)
        d[3] = p["g"] * p["r"] * hR * grow - p["eps"] * kill * hR + flow * (1 - sh_S)
        return d

    for day in range(HORIZON):
        if day in rt_set:
            x[0] *= fac_n; x[2] *= fac_n
            x[1] *= fac_h; x[3] *= fac_h
        u_c = 1.0 if day <= RT_DAYS[-1] else 0.0
        u_a = 1.0 if day in adj_on else 0.0
        for _ in range(steps):
            k1 = rhs(x, u_c, u_a); k2 = rhs(x + DT / 2 * k1, u_c, u_a)
            k3 = rhs(x + DT / 2 * k2, u_c, u_a); k4 = rhs(x + DT * k3, u_c, u_a)
            x = np.maximum(x + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0)
        hit = (~done) & (x.sum(0) >= PROG * B0) & (day > RT_DAYS[-1])
        t_prog[hit] = day + 1
        done |= hit
        if done.all():
            break
    return t_prog


def reliability_weight(rho_lo, v):
    """EARF-style: targeted share = fraction of the oracle targeting gain guaranteed at the lower bound of the
    reliability box. Gain proxy = (q - v) / (1 - v): 0 for random targeting, 1 for perfect."""
    q_lo = hit_fraction(np.maximum(rho_lo, 0), v)
    return np.clip((q_lo - v) / (1 - v), 0, 1)


def run_world(seed, n_pat, rho_true_range, rho_box_halfwidth=0.15):
    """One world: patients share a true imaging reliability rho (drawn from rho_true_range); the method sees
    a credible box [rho - h, rho + h] around a noisy estimate (an anchor measured with error)."""
    rng = np.random.Generator(np.random.PCG64DXSM(seed))
    p = sample(n_pat, rng)
    rho = rng.uniform(*rho_true_range)
    rho_hat = rho + rng.normal(0, rho_box_halfwidth / 1.645)
    q = hit_fraction(np.full(n_pat, rho), p["f_h"])
    w = reliability_weight(np.full(n_pat, rho_hat - rho_box_halfwidth), p["f_h"])
    res = {a: simulate(p, a, q, w) for a in ARMS}
    return rho, res


def contrasts(res):
    return {
        "image_vs_uniform": res["image_boost"] - res["uniform_esc"],          # primary: does targeting matter at equal dose?
        "reliab_vs_image": res["reliab_boost"] - res["image_boost"],          # integration (EARF-style)
        "reliab_vs_uniform": res["reliab_boost"] - res["uniform_esc"],
        "uniform_vs_standard": res["uniform_esc"] - res["standard"],          # does more dose help at all (descriptive)
        "oracle_vs_uniform": res["oracle_boost"] - res["uniform_esc"],        # ceiling (descriptive)
    }


def selftest():
    rng = np.random.Generator(np.random.PCG64DXSM(1))
    p = sample(200, rng)
    # 1) rho = 0 -> q ~ v (random targeting)
    q0 = hit_fraction(np.zeros(5), np.array([0.1, 0.2, 0.3, 0.4, 0.25]))
    assert np.allclose(q0, [0.1, 0.2, 0.3, 0.4, 0.25], atol=1e-3), q0
    # 2) perfect reliability -> q ~ 1
    assert np.all(hit_fraction(np.full(3, 0.999), np.array([0.1, 0.2, 0.3])) > 0.95)
    # 3) with no RT effect (alpha ~ 0) all arms identical
    p0 = dict(p); p0["alpha"] = np.full(200, 1e-9)
    t = [simulate(p0, a, np.full(200, 0.5), np.full(200, 0.5)) for a in ARMS]
    assert all(np.array_equal(t[0], ti) for ti in t[1:])
    # 4) oracle boost >= uniform >= standard on average when OER is high
    p1 = dict(p); p1["oer"] = np.full(200, 3.0)
    s, u, o = (simulate(p1, a) for a in ("standard", "uniform_esc", "oracle_boost"))
    assert u.mean() >= s.mean() and o.mean() >= u.mean(), (s.mean(), u.mean(), o.mean())
    # 5) image boost with q = v (random) behaves like uniform escalation within 3 days on average
    qv = p1["f_h"].copy()
    im = simulate(p1, "image_boost", qv)
    assert abs((im - u).mean()) < 3.0, (im - u).mean()
    print("selftest ok", {"std": s.mean(), "uni": u.mean(), "orc": o.mean(), "img_random": im.mean()})
    return 0


def dev(n_worlds=40, n_pat=150):
    rows = []
    for wi in range(n_worlds):
        rho, res = run_world(1000 + wi, n_pat, (0.0, 0.9))
        c = contrasts(res)
        rows.append({"rho": rho, **{k: float(v.mean()) for k, v in c.items()},
                     "std_median": float(np.median(res["standard"]))})
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "dev_result.json").write_text(json.dumps({"status": "development seeds 1000+", "worlds": rows}, indent=1))
    for k in ("image_vs_uniform", "reliab_vs_image", "reliab_vs_uniform", "uniform_vs_standard", "oracle_vs_uniform"):
        v = np.array([r[k] for r in rows])
        print(f"{k:22s} mean {v.mean():7.2f} days  sd {v.std(ddof=1):6.2f}")
    lo = [r for r in rows if r["rho"] < 0.3]
    hi = [r for r in rows if r["rho"] >= 0.6]
    for nm, g in (("rho<0.3", lo), ("rho>=0.6", hi)):
        if g:
            print(nm, len(g), {k: round(float(np.mean([r[k] for r in g])), 2) for k in ("image_vs_uniform", "reliab_vs_image")})
    return 0


def evaluate(n_worlds=200, n_pat=150):
    out = OUT_DIR / "eval_result.json"
    if out.exists():
        print("refusing to overwrite", out); return 1
    rows = []
    for wi in range(n_worlds):
        rho, res = run_world(900000 + wi, n_pat, (0.0, 0.9))
        c = contrasts(res)
        rows.append({"rho": rho, **{k: float(v.mean()) for k, v in c.items()}})
    summ = {}
    for k in rows[0]:
        if k == "rho":
            continue
        v = np.array([r[k] for r in rows])
        se = v.std(ddof=1) / np.sqrt(len(v))
        summ[k] = {"mean_days": float(v.mean()), "ci95": [float(v.mean() - 1.96 * se), float(v.mean() + 1.96 * se)]}
    pi = summ["image_vs_uniform"]; ri = summ["reliab_vs_image"]; ru = summ["reliab_vs_uniform"]
    summ["primary_verdict"] = "PASS" if pi["ci95"][0] > 0 and pi["mean_days"] >= 14 else "FAIL"
    summ["integration_verdict"] = "PASS" if ri["ci95"][0] > 0 and ru["ci95"][0] > 0 else "FAIL"
    import hashlib
    summ["code_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"summary": summ, "worlds": rows}, indent=1))
    print(json.dumps(summ, indent=1))
    return 0


if __name__ == "__main__":
    if "--eval" in sys.argv:
        sys.exit(evaluate())
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    if "--dev" in sys.argv:
        sys.exit(dev())
    print("use --selftest or --dev (evaluation entry point is added only after the plan is locked)")
