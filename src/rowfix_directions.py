"""rowfix before and after the change of the partner clue (canonical correlation over the genes). Only tables that were used before; made-up mistakes, not a locked test.
py -3.14 src/rowfix_directions.py build|small|test4|test4b|test3|test3b   (parts of a few minutes)"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import rowfix_test4 as T  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench2 as B2
import rowfix_bench3 as B3
import rowfix_vs_mufu as M
import rowfix_weak as S

T.SM.BEFORE = "04e1f91"  # after the imports, because rowfix_weak sets its own; last commit without the change
BUILD = ("GSE124145", "GSE43378", "GSE40583", "GSE14581")  # the change was made while looking at these
TEST3 = ("GSE63037", "GSE100534", "GSE18015")
OUT = T.B.ROOT / "output" / "rowfix_directions_2026-12-29.json"


def run(job):
    new, g, p, ref, kind, seed = job
    if new:
        T.folder(T.D4)
    true, X, bad = M.make(g, p, kind, seed)
    rid, R = B2.load(ref) if new else B3.load(ref)
    sym, out = B2.symbols(p), {}
    gene = lambda q: sym.get(q, "") or q
    for k, m in (("before", T.SM.before()), ("now", W)):
        name = m.repair(X, bad, R, rid, symbol=sym, sure=.8)["name"]
        out[k] = (*T.B.score(name, true), float(np.mean([q is not None and gene(q) != gene(t) for q, t in zip(name, true)])))
    return dict(table=g, kind=kind, seed=seed, **out)


if __name__ == "__main__":
    part = sys.argv[1]
    if part.startswith("test3"):
        J = [(0, g, p, B2.REF[p], kind, seed) for g, p, kind, seed in B3.jobs(B3.TEST) if g in TEST3]
        J = J[:len(J) // 2] if part == "test3" else J[len(J) // 2:]
    else:
        kinds = ("none", "symbol", "slip", "hidden", "resort")
        J = [(1, g, p, r, k, 6500 + i) for i, (g, p, r) in enumerate(T.fresh()) if (g in BUILD) == (part == "build") for k in kinds]
        if part != "build":
            J = J[:30] if part == "test4" else J[30:]
    if part == "small":  # 1,000 rows
        tables = [(0, g, r) for g, r in T.SM.G.TABLES.items()] + [(1, g, r) for g, p, r in T.fresh()]
        J = [(*t, w, 41000 + 100 * i, 2) for i, t in enumerate(tables) for w in ("most varying", "by chance")]
    rows = []
    with ProcessPoolExecutor(4) as ex:
        for q in ex.map(S.small if part == "small" else run, J):
            rows.append(q)
            if part == "small":
                continue
            print(q["table"], q["kind"], *[k + " " + "/".join(f"{100 * v:.2f}" for v in q[k]) for k in ("before", "now")], flush=True)
    if part == "small":
        for w in ("most varying", "by chance"):
            for k in T.SMALL:
                v = {m: np.array([r[m] for q in rows if q["rows"] == w for r in q["runs"] if r["kind"] == k]) for m in ("before", "now")}
                print(w, k, *[f"{m} {100 * a[:, 0].mean():.1f}/{100 * a[:, 1].mean():.2f} worst {100 * a[:, 1].max():.1f}" for m, a in v.items()])
    done = json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else dict(before=T.SM.BEFORE, columns=("right", "wrong", "wrong gene"))
    done[part] = rows
    OUT.write_text(json.dumps(done, indent=1, default=lambda v: v.item()), encoding="utf8")
