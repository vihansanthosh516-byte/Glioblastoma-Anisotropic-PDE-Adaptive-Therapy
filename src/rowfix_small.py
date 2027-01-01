"""rowfix before and after the change for small tables (1,000 rows), on tables that were used before. Made-up mistakes, not a locked test.
py -3.14 src/rowfix_small.py"""
import json
import subprocess
import types
from concurrent.futures import ProcessPoolExecutor

import rowfix_bench as B  # first: it also limits the math threads
import rowfix_vs_gromov as G

import numpy as np

import rowfix as W

BEFORE = "34b8930"  # last commit without the change
KINDS = ("none", "slip", "slips on both sides", "resort", "moved block", "random")
BUILT_ON = ("GSE5281", "GSE50161", "GSE100935")  # the change was made while looking at these three; the other four were only looked at afterwards


def before():
    m = types.ModuleType("rowfix_before")
    m.__file__ = W.__file__
    code = subprocess.run(["git", "show", f"{BEFORE}:src/rowfix.py"], cwd=B.ROOT, capture_output=True, text=True, encoding="utf8", check=True).stdout
    exec(compile(code.replace("cache=True", "cache=False"), "rowfix_before", "exec"), m.__dict__)
    return m


def damage(kind, n, rng):
    if kind == "slips on both sides":  # values lost at 3 to 8 places, names lost at 3 to 8 other places
        a, b = [set(rng.choice(len(n), rng.integers(3, 9), replace=False).tolist()) for _ in "ab"]
        rows, bad = [i for i in range(len(n)) if i not in a], [q for i, q in enumerate(n) if i not in b]
        z = min(len(rows), len(bad))
        return np.array(rows[:z]), bad[:z]
    if kind == "moved block":  # names sorted, the last 400 values stand first
        return np.r_[600:len(n), 0:600], sorted(n)
    return B.damage(kind, n, rng)


def run(job):
    g, what = job
    old, out = before(), []
    for s in range(1, 9) if g in BUILT_ON else range(11, 19):
        rng = np.random.default_rng(s)
        n, X, R = G.pair(g)
        k = G.rows_of(X, R, what, rng)
        n, X, R = [n[i] for i in k], X[k], R[k]
        for kind in KINDS:
            rows, bad = damage(kind, n, rng)
            true = [n[i] for i in rows]
            a, b = [B.score(m.repair(X[rows], bad, R, n, sure=.8)["name"], true) for m in (old, W)]
            out.append(dict(table=g, rows=what, built_on=g in BUILT_ON, seed=s, kind=kind, before=a, after=b))
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex:
        res = [q for v in ex.map(run, [(g, w) for g in G.TABLES for w in ("most varying", "by chance")]) for q in v]
    for w in ("most varying", "by chance"):
        for g in (*G.TABLES, "built on", "not built on"):
            q = [r for r in res if r["rows"] == w and (r["table"] == g or g == ("built on" if r["built_on"] else "not built on"))]
            for t in ("mistakes", "random"):
                v = [r for r in q if (r["kind"] == "random") == (t == "random")]
                print(f"{w:<13}{g:<13}{t:<9}", *(f"{a} {np.mean([r[a] for r in v], 0)[0]:.3f}/{np.mean([r[a] for r in v], 0)[1]:.4f}" for a in ("before", "after")), "worst wrong after", round(max(r["after"][1] for r in v), 3))
    (B.ROOT / "output/rowfix_small_2026-12-28.json").write_text(json.dumps(res, indent=1))
