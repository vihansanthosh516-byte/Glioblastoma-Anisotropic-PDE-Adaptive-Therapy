"""Locked test: choosing which patients of a new lab get a true DNA test. Fresh patients, SIMULATED survival. Rules: paper/integration_rna_choice_rules_2026-12-23.md
Modes: check (counts only) | smoke (spent practice labs) | test"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import integration_rna_choice_ablation as A
import integration_rna_choice_practice as C
import numpy as np
from integration_rna_choice_strata import strata

T, H, R, K, STEP = C.T, C.H, C.R, (20, 40), 5
FILE = H.ROOT / "data" / "external" / "integration_rna_array.json"
def doubt(eps):
    def f(P, l0, fit, done, k):
        I, G, _ = C.pieces_of(P, l0, fit)
        V, got, free = np.linalg.inv(I + 1e-6 * np.eye(len(I))), [], np.ones(len(l0), bool)
        free[list(done)] = False
        w = (1 - eps) * fit[2] + eps / 2
        m = w * (1 - w)
        for _ in range(k):
            GV = G @ V
            i = int(np.argmax(np.where(free, m * GV[:, 0] ** 2 / np.maximum(1 + m * (GV * G).sum(1), 1e-9), -1)))
            V = V - m[i] * np.outer(GV[i], GV[i]) / (1 + m[i] * GV[i] @ G[i])
            free[i] = False
            got.append(i)
        return got
    return f


RIVALS = ("random", "casecontrol", "residual", "residual_waves", "influence", "influence_waves", "strata_waves")
WAYS = RIVALS + ("fixed_waves", "no_doubt", "ours")
WAVE = {"residual_waves": A.residual, "influence_waves": C.influence, "strata_waves": strata, "fixed_waves": A.RULES["fixed_waves"], "no_doubt": C.cvar, "ours": doubt(.2)}
BETAS = (0., .3, .6, 1., 1.3)


def fresh():
    """TCGA GBM patients without RNA-seq. Sorted by ID; odd ones use the U133 machine, even ones the Agilent machine, so the two target labs share no patient."""
    J = json.loads(FILE.read_text())
    a = np.array(json.loads(H.CACHE.read_text()), float)
    m, s, x = a[:, 2].mean(), a[:, 2].std(), {k: {q[:12]: float(v) for q, v in d.items() if q.endswith("-01") and v is not None} for k, d in J["x"].items()}
    used = {q[:12] for q in J["x"]["gbm_tcga_rna_seq_v2_mrna"]} | {"TCGA-14-0871"}  # this one has RNA-seq only in the PanCancer study the source came from
    idh, age, cna = J["lgggbm_tcga_pub:IDH_STATUS"], J["gbm_tcga:AGE"], x["gbm_tcga_gistic"]
    ok = sorted(p for p in cna if p not in used and p in x["gbm_tcga_mrna_U133"] and p in x["gbm_tcga_mrna"] and p in idh and p in age)
    out = {}
    for k, (lab, prof) in enumerate((("U133", "gbm_tcga_mrna_U133"), ("Agilent", "gbm_tcga_mrna"))):
        p = ok[k::2]
        out[lab] = (np.array([x[prof][q] for q in p]), np.array([cna[q] == -2 for q in p]), np.array([[(float(age[q]) - m) / s, 0, 1, idh[q] == "WT"] for q in p], float), {})
    return out


def one(a):
    seed, lab, beta, worlds, smoke = a
    rng, (us, ys, zs, _), out = np.random.default_rng(seed), H.load(), []
    U, Y, Z, _ = (T.labs() if smoke else fresh())[lab]
    n, st = len(U), lambda q: (q - q.mean()) / q.std()
    c = np.r_[np.zeros(len(us)), np.ones(n)]
    B = H.logit(np.column_stack([st(us), zs]), ys * 1.)
    l0 = np.clip(B[0] + np.column_stack([st(U), Z]) @ B[1:], -7, 7)
    for _ in range(worlds):
        x, zz = np.r_[ys, Y] * 1., np.vstack([zs, Z])
        eta = beta * x + zz @ np.array([.35, .5, .8, 1.2]) + .4 * rng.standard_normal(len(x)) + .3 * rng.standard_normal() * c
        life, cens = (rng.exponential(1, len(x)) / np.exp(eta - 1.2)) ** (1 / 1.3), rng.uniform(.3, 5, len(x))
        d = dict(t=np.minimum(life, cens), e=(life <= cens) * 1., x=x, z=zz, v=np.r_[us, U], c=c)
        E, D = R.strata(d)
        P = R.Pool(d, E, D)
        ref, f0, perm = H.pwe(np.column_stack([x, zz]), E, D, np.ones(len(x)))[0][0], C.em(P, l0, Y, []), rng.permutation(n)
        dead, hi = P.Dt.sum(1) > 0, l0 > np.median(l0)
        cell = [perm[(dead[perm] == p) & (hi[perm] == q)] for p in (True, False) for q in (True, False)]
        lists = {"random": perm.tolist(), "casecontrol": [int(v[r]) for r in range(n) for v in cell if r < len(v)], "residual": A.residual(P, l0, f0, [], 40), "influence": C.influence(P, l0, f0, [], 40)}
        row = []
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
            row.append(r)
        out.append(row)
    return out


def check():
    for lab, (u, y, z, _) in fresh().items():
        print(lab, "n", len(u), "losses", int(y.sum()), "RNA quartiles", np.percentile(u, [0, 25, 50, 75, 100]).round(2).tolist(), "IDHwt", int(z[:, 3].sum()), "missing", int(np.isnan(np.c_[u, z]).sum()))


def run(smoke, base, worlds):
    L, t0 = list(T.labs() if smoke else fresh()), time.time()
    grid = [(lab, b, r) for lab in L for b in BETAS for r in range(4)]
    with ProcessPoolExecutor(6) as ex:
        X = np.array(list(ex.map(one, [(base + 1000 * q, g[0], g[1], worlds // 4, smoke) for q, g in enumerate(grid)])))  # part, world, way, k
    e = np.abs(X)
    failed = dict(zip(WAYS, np.isnan(e).sum((0, 1, 3)).tolist()))
    e = np.where(np.isnan(e), np.nanmax(e, (1, 2), keepdims=True), e)
    rng, res, i = np.random.default_rng(1), {}, WAYS.index("ours")
    for lab in L + ["all"]:
        s = e[[q for q, g in enumerate(grid) if lab in (g[0], "all")]]
        t = np.array([[c[rng.integers(0, len(c), len(c))].mean((0, 2)) for c in s] for _ in range(1000)]).mean(1)
        m = s.mean((0, 1))
        res[lab] = {w: {"mean_error": float(m[j].mean()), "error_20_40": m[j].tolist(), "ours_lower": float(1 - m[i].mean() / m[j].mean()), "ci95": np.percentile(1 - t[:, i] / t[:, j], [2.5, 97.5]).tolist()} for j, w in enumerate(WAYS)}
    bias = max(abs(float(np.nanmean(X[[q for q, g in enumerate(grid) if g[0] == lab and g[1] == 0]][:, :, i, k]))) for lab in L for k in range(2))
    best = min(RIVALS, key=lambda w: res["all"][w]["mean_error"])
    rules = {"1_below_every_rival": all(res["all"][w]["ci95"][0] > 0 for w in RIVALS), "2_at_least_5pct_below_best_rival": res["all"][best]["ours_lower"] >= .05,
             "3_not_worse_than_best_rival_in_any_lab": all(res[lab]["ours"]["mean_error"] <= res[lab][best]["mean_error"] for lab in L), "4_null_bias": bias <= .05}
    out = {"simulated_survival": True, "smoke": smoke, "seed": base, "worlds_per_cell": worlds, "seconds": round(time.time() - t0), "failed": failed, "best_rival": best, "null_bias_ours": bias, "rules": rules,
           "PASS": all(rules.values()), "secondary_planning_for_RNA_quality_helps": res["all"]["fixed_waves"]["ci95"][0] > 0, "results": res}
    if not smoke:
        (H.ROOT / "output" / "integration_rna_choice_test_2026-12-23.json").write_text(json.dumps(out, indent=1))
    for lab, r in res.items():
        print(lab)
        for w, v in r.items():
            print(f"  {w:<16}{v['error_20_40'][0]:.4f} | {v['error_20_40'][1]:.4f}  ours lower by {100 * v['ours_lower']:.1f}% ({100 * v['ci95'][0]:.1f} to {100 * v['ci95'][1]:.1f})")
    print({k: v for k, v in out.items() if k != "results"})


if __name__ == "__main__":
    {"check": check, "smoke": lambda: run(True, 8_939_000_000, 8), "test": lambda: run(False, 8_940_000_000, 200)}[sys.argv[1]]()
