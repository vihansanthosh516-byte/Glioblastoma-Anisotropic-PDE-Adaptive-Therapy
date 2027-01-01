"""the strong-evidence rule on whole tables: without the rule and with it (trust=2). Only tables that were used before; made-up mistakes, not a locked test.
py -3.14 src/rowfix_keep_whole.py build|test4|test3   (three parts, each a few minutes)"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import rowfix_test4 as T  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench2 as B2
import rowfix_bench3 as B3
import rowfix_vs_mufu as M

BUILD = ("GSE35493", "GSE43378")  # the rule for whole tables was tried on these two first
CHECK4 = ("GSE104291", "GSE124145", "GSE40583", "GSE118791", "GSE58399", "GSE14581")
CHECK3 = ("GSE63037", "GSE100534", "GSE18015")
TRUST = (0, 1, 1.5, 2, 3)  # 0 = no rule
OUT = T.B.ROOT / "output" / "rowfix_keep_whole_2026-12-29.json"


def run(job):
    new, g, p, ref, kind, seed = job
    if new:
        T.folder(T.D4)
    true, X, bad = M.make(g, p, kind, seed)
    rid, R = B2.load(ref) if new else B3.load(ref)
    r = W.repair(X, bad, R, rid, symbol=B2.symbols(p), sure=.8, trust=-1e9)
    fit, chance = r.get("fit", np.zeros(len(true))), r.get("chance", 0)
    return dict(table=g, kind=kind, seed=seed, right_wrong=[T.B.score([q if c == 0 or v > c * chance else None for q, v in zip(r["name"], fit)], true) for c in TRUST])


if __name__ == "__main__":
    part = sys.argv[1]
    if part == "test3":
        J = [(0, g, p, B2.REF[p], kind, seed) for g, p, kind, seed in B3.jobs(B3.TEST) if g in CHECK3]
    else:
        kinds = dict.fromkeys(("none", "symbol", "slip", "hidden", "resort"))
        J = [(1, g, p, r, k, 6300 + i) for i, (g, p, r) in enumerate(T.fresh()) if g in (BUILD if part == "build" else CHECK4) for k in kinds]
    done = json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else dict(trust=TRUST)
    done[part] = []
    with ProcessPoolExecutor(4) as ex:
        for q in ex.map(run, J):
            done[part].append(q)
            print(q["table"], q["kind"], *[f"{100 * a:.1f}/{100 * b:.2f}" for a, b in q["right_wrong"]], flush=True)
    OUT.write_text(json.dumps(done, indent=1, default=lambda v: v.item()), encoding="utf8")
