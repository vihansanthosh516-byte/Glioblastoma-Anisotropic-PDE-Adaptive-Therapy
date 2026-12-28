"""Third rowfix benchmark: rowfix as it is (not changed) against MuFu (our copy) and CADE 6.0.0 (real code), each also on its own ground, on fresh tables.
py -3.14 src/rowfix_bench3.py test [workers]      Rules: paper/rowfix_test3_rules_DRAFT_2026-12-28.md
Needs R, and CADE in data/external/cade (the unpacked cade_6.0.0.zip, Zenodo 23662041)."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import rowfix_bench as B  # also limits the math threads
import rowfix_bench2 as B2
import rowfix_vs_mufu as M
from rowfix_speed import full_speed

import numpy as np

import rowfix as W

ROOT = B.ROOT
D, LIST = ROOT / "data/external/rowfix_test3", ROOT / "output/rowfix_test3_tables_2026-12-28.tsv"
OUT = ROOT / "output/rowfix_test3_2026-12-28.json"
CADE = ROOT / "data/external/cade/src/cade/R/15-deposit.R"
RS = os.environ.get("RSCRIPT") or shutil.which("Rscript") or "C:/Program Files/R/R-4.5.2/bin/Rscript.exe"
KINDS, COPY = B2.KINDS + M.PLATE, ("symbol", "resort")  # COPY: kinds that are also run with a copy of the same data, the ground of CADE

B2.D = B.G = D  # all tables of this test come from one folder
B2.GENES = {p: D / f"{q}.annot.gz" for p, q in dict(GPL570="GPL570", GPL96="GPL96", GPL571="GPL96", GPL10558="GPL10558", GPL6244="GPL6244").items()}
B2.REF = {}
TEST = {}
if LIST.exists():
    for q in (l.split("\t") for l in LIST.read_text(encoding="utf8").splitlines()[1:]):
        if q[0] == "test":
            TEST[q[1]] = q[2]
        else:
            B2.REF |= {p: q[1] for p in (("GPL96", "GPL571") if q[2] in ("GPL96", "GPL571") else (q[2],))}
load = B2.load


def groups(V, k=4):
    """mean of 4 groups of samples: less noise than the single arrays of the MuFu paper"""
    return np.column_stack([V[:, i::k].mean(1) for i in range(k)])


def cade(T, true, Q):
    """Q: name of the reference -> (table, reference, names of the reference). Every reference in one R session"""
    out = {}
    with tempfile.TemporaryDirectory() as t:
        for i, (X, R, _) in enumerate(Q.values()):
            d = Path(t) / f"{i}"
            d.mkdir()
            X.T.astype("<f8").tofile(d / "table.bin")
            R.T.astype("<f8").tofile(d / "reference.bin")
            (d / "size.txt").write_text("{} {} {} {}".format(*X.shape, *R.shape))
        subprocess.run([RS, "--vanilla", (ROOT / "src/rowfix_vs_cade.R").as_posix(), CADE.as_posix(), Path(t).as_posix()], check=True)
        for i, (k, (X, _, rn)) in enumerate(Q.items()):
            names = [None] * len(X)
            for q, j in zip(rn, np.fromfile(Path(t) / f"{i}" / "pi.bin", "<i4")):
                names[j - 1] = q
            out[k] = names, (Path(t) / f"{i}" / "answer.txt").read_text(encoding="utf8").splitlines()
    return out


def run(job):
    g, p, kind, seed = job
    full_speed()
    t0, crash = time.time(), []
    true, X, bad = M.make(*job)
    rid, R = load(B2.REF[p])
    sym = B2.symbols(p)
    Xc, Rc = W.clean(X), W.clean(R)
    x, ref = W.nscore(Xc.mean(1)), dict(zip(rid, W.nscore(Rc.mean(1))))
    O, at = W.orders(bad) | W.by_symbol(bad, sym), {k: i for i, k in enumerate(rid)}

    def tool(V, r, rn):
        try:
            return W.repair(V, bad, r, rn, symbol=sym, sure=.8)
        except Exception as e:  # a crash counts as no names, and is reported
            crash.append(repr(e))
            return dict(name=[None] * len(V), prob=np.zeros(len(V)))

    def most(V, r):  # plates from every name order that rowfix knows, keep the one with most repaired rows
        q = [M.mufu(V, r, list(o), at, M.helped) for o in O.values()]
        return max(q, key=lambda v: sum(k is not None for k in v))

    r = tool(X, R, rid)
    ours = time.time() - t0
    h, c = [i for i, k in enumerate(true) if k in at], min(X.shape[1], R.shape[1])
    s = sorted(true[i] for i in h)
    a = cade(X, true, {"other lab": (Xc[h][:, :c], Rc[[at[k] for k in s]][:, :c], s)})["other lab"]  # all the help we can give: same probes, same number of samples
    ca = [None] * len(X)
    for i, k in zip(h, a[0]):
        ca[i] = k
    out = {"nothing": bad, "one shift": B.one_shift(x, ref, O), "window by window": B.by_window(x, ref, O), "CADE": ca,
           "MuFu, as in the paper": M.mufu(Xc, Rc, bad, at, M.by_paper), "MuFu, generous rule": M.mufu(Xc, Rc, bad, at, M.helped),
           "MuFu, all name orders": most(Xc, Rc), "MuFu, all name orders and mean values": most(groups(Xc), groups(Rc)), "rowfix": r["name"]}
    gene = lambda v: [sym.get(k) or None if k else None for k in v]
    tg, res = gene(true), {}
    has = [i for i, k in enumerate(tg) if k]
    for k, v in out.items():
        v = list(v) + [None] * (len(true) - len(v))
        gv = gene(v)
        res[k] = M.score(v, true, bad) | dict(gene=B.score([gv[i] for i in has], [tg[i] for i in has]))
    copy = {}
    if kind in COPY:
        order = sorted(range(len(true)), key=lambda i: true[i])
        rn, E = [true[i] for i in order], Xc[order].astype("f8")
        refs = {"exact copy": E, "copy rounded to 2 decimals": np.round(E, 2)}
        cc = cade(X, true, {k: (Xc.astype("f8"), v, rn) for k, v in refs.items()})
        for k, v in refs.items():
            copy[k] = {"CADE": B.score(cc[k][0], true), "rowfix": B.score(tool(X, v, rn)["name"], true)}
    return dict(table=g, platform=p, kind=kind, seed=seed, rows=len(X), seconds_rowfix=round(ours), seconds=round(time.time() - t0), crash=crash, cade_says=a[1],
                says_wrong=float(sum(1 - q for k, q in zip(r["name"], r["prob"]) if k) / len(X)), scores=res, copy=copy)


def jobs(tables, base=9_500_000):
    return [(g, p, k, base + 100 * i + j) for i, (g, p) in enumerate(tables.items()) for j, k in enumerate(KINDS)]


def show(r):
    print(f"{r['table']:<10}{r['kind']:<26}{r['seconds']:>5}s", " | ".join(f"{k} {v['all'][0]:.3f}/{v['all'][1]:.3f}" for k, v in r["scores"].items()), r["copy"] or "", r["crash"] or "", flush=True)


if __name__ == "__main__":
    if sys.argv[1] != "test" or not TEST:
        sys.exit("usage: test [workers]; the tables must be downloaded first")
    if OUT.exists():
        sys.exit("the test was already run")
    part = D / "test_parts"  # finished runs are kept, so a stopped test goes on where it was. Nothing is printed about results before the end.
    part.mkdir(exist_ok=True)
    J = [j for j in jobs(TEST) if not (part / f"{j[3]}.json").exists()]
    for g in list(TEST) + list(B2.REF.values()):
        load(g)
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as ex:
        for j, r in zip(J, ex.map(run, J)):
            (part / f"{j[3]}.json").write_text(json.dumps(r))
            print(j[0], j[2], r["seconds"], "s", flush=True)
    OUT.write_text(json.dumps(dict(simulated_mistakes=True, runs=[json.loads((part / f"{j[3]}.json").read_text()) for j in jobs(TEST)]), indent=1))
