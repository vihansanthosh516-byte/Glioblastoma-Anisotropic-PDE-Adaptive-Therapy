"""REAL survival test of choosing which patients get a DNA test: the 155 TCGA array patients. Rules: paper/integration_rna_choice_real_rules_2026-12-24.md
Truth = the log HR of CDKN2A loss when ALL true labels are used, on the same patients. TCGA source patients give only the RNA label odds; their survival is NOT used.
Repeats: random groups of 100 of the 155. Intervals over patients: infinitesimal jackknife for subsampling.
Modes: check | power SEED DATASETS B (SIMULATED survival; with CHOICE_FAST=1 only ours, random and a second random pick) | fetch | test"""
import json
import os
import sys
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor

import integration_rna_choice_test as Q
import numpy as np

A, C, H, R = Q.A, Q.C, Q.H, Q.R
_inf = C.influence
from integration_rna_choice_tao import tao  # noqa: E402  (its import swaps two rivals; put them back)
C.influence = _inf
SURV = Q.FILE.with_name("integration_rna_array_survival.json")
OUT = H.ROOT / "output" / "integration_rna_choice_real_2026-12-24.json"
ONE = {"residual": A.residual, "influence": _inf, "tao": tao}
WAVE = {"residual_waves": A.residual, "influence_waves": _inf, "tao_waves": tao, "strata_waves": Q.strata, "fixed_waves": A.RULES["fixed_waves"], "no_doubt": C.cvar, "ours": Q.doubt(.2)}
RIVALS = ("random", "casecontrol", "residual", "residual_waves", "influence", "influence_waves", "tao", "tao_waves", "strata_waves")
WAYS = ("random", "random2", "ours") if os.environ.get("CHOICE_FAST") else RIVALS + ("fixed_waves", "no_doubt", "ours")
K, STEP, M = (20, 40), 5, 100


def patients():
    """ids, label odds from RNA (each machine standardized on its own), true loss, age and IDH wild type"""
    us, ys, zs, _ = H.load()
    st = lambda q: (q - q.mean()) / q.std()
    B = H.logit(np.column_stack([st(us), zs]), ys * 1.)
    ids, l0, y, z = [], [], [], []
    J = json.loads(Q.FILE.read_text())
    x = {k: {q[:12]: float(v) for q, v in d.items() if q.endswith("-01") and v is not None} for k, d in J["x"].items()}
    used = {q[:12] for q in J["x"]["gbm_tcga_rna_seq_v2_mrna"]} | {"TCGA-14-0871"}
    ok = sorted(p for p in x["gbm_tcga_gistic"] if p not in used and p in x["gbm_tcga_mrna_U133"] and p in x["gbm_tcga_mrna"] and p in J["lgggbm_tcga_pub:IDH_STATUS"] and p in J["gbm_tcga:AGE"])
    for k, (u, yy, zz, _) in enumerate(Q.fresh().values()):
        ids += ok[k::2]
        l0.append(np.clip(B[0] + np.column_stack([st(u), zz]) @ B[1:], -7, 7))
        y.append(yy)
        z.append(zz[:, [0, 3]])
    y = np.concatenate(y)
    assert all((x["gbm_tcga_gistic"][p] == -2) == v for p, v in zip(ids, y))
    return ids, np.concatenate(l0), y, np.vstack(z)


def errors(seed, l0, Y, Z, t, e):
    """error of each way at 20 and 40 tests in one group of patients"""
    rng, n = np.random.default_rng(seed), len(Y)
    E, D = H.pieces(t, e)
    P = R.Pool(dict(c=np.ones(n), x=Y * 1., z=Z), E, D)
    ref, f0, perm = H.pwe(np.column_stack([Y * 1., Z]), E, D, np.ones(n))[0][0], C.em(P, l0, Y, []), rng.permutation(n)
    dead, hi = e > 0, l0 > np.median(l0)
    cell = [perm[(dead[perm] == p) & (hi[perm] == q)] for p in (True, False) for q in (True, False)]
    lists = {"random": perm.tolist(), "random2": rng.permutation(n).tolist(), "casecontrol": [int(v[r]) for r in range(n) for v in cell if r < len(v)], **{q: g(P, l0, f0, [], 40) for q, g in ONE.items() if q in WAYS}}
    out = []
    for q in WAYS:
        try:
            if q in lists:
                r = [C.em(P, l0, Y, lists[q][:k], f0)[0][0] - ref for k in K]
            else:
                f, done, r = f0, [], []
                for _ in range(K[-1] // STEP):
                    done = done + WAVE[q](P, l0, f, done, STEP)
                    f = C.em(P, l0, Y, done, f)
                    if len(done) in K:
                        r.append(f[0][0] - ref)
        except (np.linalg.LinAlgError, ValueError, FloatingPointError):
            r = [np.nan] * 2
        out.append(r)
    return out


def job(a):
    seed, B, t, e, l0, y, z = a
    rng, N, res = np.random.default_rng(seed), np.zeros((B, len(y))), []
    for b in range(B):
        i = rng.choice(len(y), M, replace=False)
        N[b, i] = 1
        res.append(errors(seed * 1000 + b, l0[i], y[i], z[i], t[i], e[i]))
    return N, np.array(res)


def summary(N, X):
    """mean error, drop against each way, 95% interval over patients (infinitesimal jackknife, bias corrected; never below the repeat noise)"""
    e = np.abs(X)
    failed = np.isnan(e).sum((0, 2))
    e = np.where(np.isnan(e), np.nanmax(e), e).mean(2)
    n, B, i, m = N.shape[1], len(N), WAYS.index("ours"), e.mean(0)
    out = {}
    for j, w in enumerate(WAYS):
        d = e[:, i] - e[:, j]
        cov = ((N - N.mean(0)) * (d - d.mean())[:, None]).mean(0)
        f = n * (n - 1) / (n - M) ** 2
        se = max(f * (cov ** 2).sum() - f * n * N.var(0).mean() * d.var() / B, d.var() / B) ** .5
        out[w] = {"mean_error": float(m[j]), "error_20_40": np.abs(X[:, j]).mean(0).tolist(), "ours_lower": float(1 - m[i] / m[j]), "difference": float(m[i] - m[j]), "ci95": [float(m[i] - m[j] - 1.96 * se), float(m[i] - m[j] + 1.96 * se)], "failed": int(failed[j])}
    return out


def verdict(r):
    best = min((w for w in RIVALS if w in r), key=lambda w: r[w]["mean_error"])
    return best, {"1_clearly_below_random": r["random"]["ci95"][1] < 0, "2_at_least_20pct_below_random": r["random"]["ours_lower"] >= .20}


def sim(a):
    seed, beta, B = a
    _, l0, y, z = patients()
    rng, n = np.random.default_rng(seed), len(y)
    eta = beta * y + z @ np.array([.35, 1.2]) + .4 * rng.standard_normal(n)
    life, cens = (rng.exponential(1, n) / np.exp(eta - 1.2)) ** (1 / 1.3), rng.uniform(.3, 5, n)
    N, X = job((seed, B, np.minimum(life, cens), (life <= cens) * 1., l0, y, z))
    r = summary(N, X)
    best, v = verdict(r)
    if "random2" in WAYS:  # two random picks do not differ, so this must stay near 2.5% each way
        X2 = X.copy()
        X2[:, WAYS.index("ours")] = X[:, WAYS.index("random2")]
        c = summary(N, X2)["random"]["ci95"]
        v = {**v, "false_alarm_two_random_picks": c[1] < 0 or c[0] > 0}
    return beta, best, v, {w: (q["mean_error"], q["ci95"][1] < 0) for w, q in r.items()}


def main():
    mode = sys.argv[1]
    ids, l0, y, z = patients()
    if mode == "check":
        print("patients", len(ids), "unique", len(set(ids)), "losses", int(y.sum()), "IDHwt", int(z[:, 1].sum()))
    if mode == "power":
        s, n, B = map(int, sys.argv[2:5])
        t0 = time.time()
        with ProcessPoolExecutor(6) as ex:
            R_ = list(ex.map(sim, [(s + q, (0., .3, .6)[q % 3], B) for q in range(n)]))
        print("SIMULATED survival,", n, "data sets,", B, "groups each, seconds", round(time.time() - t0))
        for k in R_[0][2]:
            print(" ", k, round(np.mean([r[2][k] for r in R_]), 2))
        print("  pass", round(np.mean([r[2]["1_clearly_below_random"] and r[2]["2_at_least_20pct_below_random"] for r in R_]), 2))
        for w in WAYS:
            print(f"  {w:<16} mean error {np.mean([r[3][w][0] for r in R_]):.4f}  data sets where ours is lower {np.mean([r[3]['ours'][0] < r[3][w][0] for r in R_]):.2f}  clearly lower {np.mean([r[3][w][1] for r in R_]):.2f}")
    if mode == "fetch":
        out = {}
        for a in ("OS_MONTHS", "OS_STATUS"):
            r = json.load(urllib.request.urlopen(urllib.request.Request(f"https://www.cbioportal.org/api/studies/gbm_tcga/clinical-data?clinicalDataType=PATIENT&attributeId={a}&pageSize=100000", headers={"Accept": "application/json"}), timeout=60))
            out[a] = {q["patientId"]: q["value"] for q in r if q["patientId"] in set(ids)}
        SURV.write_text(json.dumps(out))
        print({a: len(v) for a, v in out.items()})
    if mode == "test":
        J = json.loads(SURV.read_text())
        t = np.array([float(J["OS_MONTHS"].get(p, "nan")) for p in ids])
        e = np.array([J["OS_STATUS"].get(p, "") for p in ids])
        ok = np.isfinite(t) & (t > 0) & np.array([q[:1] in "01" and q != "" for q in e])
        t, e, l0, y, z = t[ok], np.array([q[:1] == "1" for q in e[ok]]) * 1., l0[ok], y[ok], z[ok]
        with ProcessPoolExecutor(6) as ex:
            G = list(ex.map(job, [(8_970_000 + q, 75, t, e, l0, y, z) for q in range(40)]))
        r = summary(np.vstack([g[0] for g in G]), np.concatenate([g[1] for g in G]))
        best, v = verdict(r)
        E, D = H.pieces(t, e)
        full = float(H.pwe(np.column_stack([y * 1., z]), E, D, np.ones(len(y)))[0][0])
        out = {"real_survival": True, "patients": int(ok.sum()), "deaths": int(e.sum()), "losses": int(y.sum()), "log_hr_all_true_labels": full, "groups": 3000, "best_rival": best, "rules": v, "PASS": all(v.values()), "results": r}
        OUT.write_text(json.dumps(out, indent=1))
        for w in WAYS:
            q = r[w]
            print(f"  {w:<16}{q['error_20_40'][0]:.4f} | {q['error_20_40'][1]:.4f}  ours lower by {100 * q['ours_lower']:.1f}%  difference {q['difference']:+.4f} ({q['ci95'][0]:+.4f} to {q['ci95'][1]:+.4f}) failed {q['failed']}")
        print({k: q for k, q in out.items() if k != "results"})


if __name__ == "__main__":
    main()
