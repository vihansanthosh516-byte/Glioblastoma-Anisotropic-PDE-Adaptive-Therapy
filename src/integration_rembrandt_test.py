"""Patient choice on REMBRANDT. Same methods, groups and intervals as src/integration_rna_choice_real.py.
Modes: link (RNA against DNA, no survival) | power SEED DATASETS GROUPS (SIMULATED survival on the real REMBRANDT patients) | test (REAL survival, once)
Rules: paper/integration_rembrandt_rules_2026-12-25.md"""
import os
import sys

if sys.argv[1:2] == ["power"]:
    os.environ["CHOICE_FAST"] = "1"
from concurrent.futures import ProcessPoolExecutor

import integration_rembrandt_data as P
import numpy as np

Z = P.Z
if os.environ.get("CHOICE_FAST"):
    Z.WAYS = ("random", "random2", "residual", "ours")


def sim(a):
    seed, beta, B = a
    _, l0, y, z = P.patients()
    rng, n = np.random.default_rng(seed), len(y)
    eta = beta * y + z @ np.array([.35, 0, .9, .4]) + .4 * rng.standard_normal(n)
    life, cens = (rng.exponential(1, n) / np.exp(eta - .6)) ** (1 / 1.3), rng.uniform(.3, 5, n)
    N, X = Z.job((seed, B, np.minimum(life, cens), (life <= cens) * 1., l0, y, z))
    r = Z.summary(N, X)
    X2 = X.copy()
    X2[:, Z.WAYS.index("ours")] = X[:, Z.WAYS.index("random2")]
    c = Z.summary(N, X2)["random"]["ci95"]
    return [(r[w]["mean_error"], r[w]["difference"], r[w]["ci95"][1] < 0) for w in Z.WAYS] + [(0, 0, c[1] < 0 or c[0] > 0)]


if __name__ == "__main__":
    if sys.argv[1] == "link":
        ids, l0, y, z = P.patients()
        auc = lambda s: float(np.mean([(l0[s & ~y] < v).mean() + .5 * (l0[s & ~y] == v).mean() for v in l0[s & y]]))
        g = z[:, 2] == 1
        print("RNA separates loss from no loss, AUC: all", round(auc(y == y), 3), "| glioblastoma", round(auc(g), 3), "losses", int((g & y).sum()), "of", int(g.sum()))
    if sys.argv[1] == "power":
        s, D, B = map(int, sys.argv[2:5])
        with ProcessPoolExecutor(6) as ex:
            A = np.array(list(ex.map(sim, [(s + q, (0., .3, .6)[q % 3], B) for q in range(D)])))
        print("SIMULATED survival,", D, "data sets,", B, "groups")
        for j, w in enumerate(Z.WAYS):
            print(f"  {w:<10} mean error {A[:, j, 0].mean():.4f}  ours lower in {np.mean(A[:, j, 1] < 0):.2f}  clearly lower in {A[:, j, 2].mean():.2f}")
        print("  false alarm, two random picks:", A[:, -1, 2].mean().round(2))
    if sys.argv[1] == "test":
        import csv
        import gzip
        import json
        ids, l0, y, z = P.patients()
        with gzip.open(P.D / "GSE108474_REMBRANDT_clinical.data.txt.gz", "rt", encoding="latin1") as f:
            c = {q["SUBJECT_ID"]: q for q in csv.DictReader(f, delimiter="\t")}
        num = lambda v: float(v) if v.strip().replace(".", "", 1).isdigit() else np.nan
        t, e = np.array([num(c[p]["OVERALL_SURVIVAL_MONTHS"]) for p in ids]), np.array([num(c[p]["EVENT_OS"]) for p in ids])
        ok = np.isfinite(t) & (t > 0) & np.isin(e, (0, 1))
        t, e, l0, y, z = t[ok], e[ok], l0[ok], y[ok], z[ok]
        with ProcessPoolExecutor(6) as ex:
            G = list(ex.map(Z.job, [(8_998_000 + q, 75, t, e, l0, y, z) for q in range(40)]))
        r = Z.summary(np.vstack([g[0] for g in G]), np.concatenate([g[1] for g in G]))
        best, v = Z.verdict(r)
        E, D = Z.H.pieces(t, e)
        full = float(Z.H.pwe(np.column_stack([y * 1., z]), E, D, np.ones(len(y)))[0][0])
        out = {"real_survival": True, "patients": int(ok.sum()), "deaths": int(e.sum()), "losses": int(y.sum()), "log_hr_all_true_labels": full, "groups": 3000, "best_rival": best, "rules": v, "PASS": all(v.values()),
               "secondary_clearly_below_residual": r["residual"]["ci95"][1] < 0, "results": r}
        (Z.H.ROOT / "output" / "integration_rembrandt_test_2026-12-25.json").write_text(json.dumps(out, indent=1))
        for w in Z.WAYS:
            q = r[w]
            print(f"  {w:<16}{q['error_20_40'][0]:.4f} | {q['error_20_40'][1]:.4f}  ours lower by {100 * q['ours_lower']:.1f}%  difference {q['difference']:+.4f} ({q['ci95'][0]:+.4f} to {q['ci95'][1]:+.4f}) failed {q['failed']}")
        print({k: q for k, q in out.items() if k != "results"})
