"""CADE 6.0.0 verify_deposit() (Hu 2026, Zenodo 23662041) on the PRACTICE tables of rowfix_bench2, same made-up mistakes and seeds.
A check of what each tool can use, not a locked test.   py -3.14 src/rowfix_vs_cade.py cade | own [workers]"""
import json
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import rowfix_bench as B
import rowfix_bench2 as B2

import numpy as np

import rowfix as W

RS = "C:/Program Files/R/R-4.5.2/bin/Rscript.exe"
CADE = B.ROOT / "data/external/cade/src/cade/R/15-deposit.R"
OUT = B.ROOT / "output"
JOBS = [(g, p, k, 9_300_000 + 100 * i + j) for i, (g, p) in enumerate(B.PRACTICE.items()) for j, k in enumerate(B2.KINDS)]


def make(g, p, kind, seed):
    rng = np.random.default_rng(seed)
    n, X = B2.load(g)
    rows, bad = B2.damage(kind, n, B2.symbols(p), rng)
    return n, X.astype("f8"), rows, bad


def references(n, X, rows, bad, p):
    """name of the reference: (table given to CADE, its right names, reference, names of the reference)"""
    T, true = X[rows], [n[i] for i in rows]
    keep = np.sort(rows)
    m = [n[i] for i in keep]
    yield "exact copy", T, true, X, n
    yield "exact copy, cut to the same rows", T, true, X[keep], m
    yield "copy rounded to 2 decimals, cut to the same rows", T, true, np.round(X[keep], 2), m
    yield "copy on another scale, cut to the same rows", T, true, 2 ** (X[keep] / 4), m
    rid, R = B2.load(B2.REF[p])
    yield "other lab", T, true, R.astype("f8"), rid
    at = {k: i for i, k in enumerate(rid)}  # all the help we can give: same probes and same number of samples
    h, c = [i for i, k in enumerate(true) if k in at], min(X.shape[1], R.shape[1])
    q = sorted(true[i] for i in h)
    yield "other lab, cut to the same size", T[h][:, :c], [true[i] for i in h], R[[at[k] for k in q]][:, :c].astype("f8"), q


def cade(job):
    g, p, kind, seed = job
    n, X, rows, bad = make(*job)
    assert np.isfinite(X).all()
    res = []
    with tempfile.TemporaryDirectory() as t:
        Q = list(references(n, X, rows, bad, p))
        for i, (_, T, _, R, _) in enumerate(Q):
            d = Path(t) / f"{i}"
            d.mkdir()
            T.T.astype("<f8").tofile(d / "table.bin")
            R.T.astype("<f8").tofile(d / "reference.bin")
            (d / "size.txt").write_text("{} {} {} {}".format(*T.shape, *R.shape))
        subprocess.run([RS, "--vanilla", (B.ROOT / "src/rowfix_vs_cade.R").as_posix(), CADE.as_posix(), Path(t).as_posix()], check=True)
        for i, (what, T, true, _, rn) in enumerate(Q):
            d = Path(t) / f"{i}"
            names = [None] * len(T)
            for k, j in zip(rn, np.fromfile(d / "pi.bin", "<i4")):
                names[j - 1] = k
            a = (d / "answer.txt").read_text(encoding="utf8").splitlines()
            res.append(dict(table=g, kind=kind, seed=seed, reference=what, rows=len(T), verdict=a[0], fingerprint=a[1], reason=a[2], right_wrong=B.score(names, true)))
    return res


def own(job):
    """rowfix when the reference is the correct copy itself: the case CADE was made for"""
    n, X, rows, bad = make(*job)
    t0 = time.time()
    r = W.repair(X[rows], bad, X, n, symbol=B2.symbols(job[1]), sure=.8)
    return dict(table=job[0], kind=job[2], seed=job[3], reference="exact copy", seconds=round(time.time() - t0), right_wrong=B.score(r["name"], [n[i] for i in rows]))


if __name__ == "__main__":
    mode, workers = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4
    jobs = JOBS if mode == "cade" else [j for j in JOBS if j[0] == "GSE50161" and j[2] in ("symbol", "resort", "random")]
    with ProcessPoolExecutor(workers) as ex:
        res = list(ex.map(cade if mode == "cade" else own, jobs))
    res = [q for r in res for q in r] if mode == "cade" else res
    for q in res:
        print(q["table"], q["kind"], "|", q["reference"], "|", q.get("verdict", ""), q.get("fingerprint", ""), q.get("reason", ""), "|", [round(float(v), 3) for v in q["right_wrong"]], flush=True)
    (OUT / f"rowfix_vs_cade_{mode}_2026-12-28.json").write_text(json.dumps(dict(simulated_mistakes=True, practice_tables=True, runs=res), indent=1))
