"""Second rowfix benchmark: tables sorted by gene symbol while their names are sorted by probe name, plus the kinds of the first benchmark.
py -3.14 src/rowfix_bench2.py look | practice | test [workers]      Rules: paper/rowfix_test2_rules_2026-12-26.md"""
import gzip
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import rowfix_bench as B  # also limits the math threads
from rowfix_speed import full_speed

import numpy as np

import rowfix as W

D = B.ROOT / "data/external/rowfix_test2"
REF = {**B.REF, "GPL571": "GSE87823", "GPL6244": "GSE66463"}
GENES = {"GPL570": D / "GPL570.annot.gz", "GPL96": D / "GPL96.annot.gz", "GPL571": D / "GPL96.annot.gz",
         "GPL10558": B.ROOT / "data/external/gse116520/GPL10558.annot.gz", "GPL6244": B.ROOT / "data/external/rowfix_proof/GPL6244.annot.gz"}
TEST = {q[1]: q[2] for q in (l.split("\t") for l in (B.ROOT / "output/rowfix_test2_list_2026-12-26.tsv").read_text(encoding="utf8").splitlines()) if q[0] == "test"}
SYM = ("symbol", "symbol lost")
KINDS = SYM + B.KINDS
CHANGED = .1  # share of probes that have another symbol in the gene list used for the damage


def load(g):
    if (B.G / f"{g}.npz").exists():
        return B.load(g)
    c = D / f"{g}.npz"
    if not c.exists():
        ids, rows, on = [], [], False
        with gzip.open(D / f"{g}_series_matrix.txt.gz", "rt", encoding="utf8", errors="replace") as h:
            for l in h:
                if l.startswith("!series_matrix_table_begin"):
                    on = True
                    next(h)
                elif l.startswith("!series_matrix_table_end"):
                    break
                elif on:
                    q = l.rstrip("\r\n").split("\t")
                    ids.append(q[0].strip('"'))
                    rows.append([float(v) if v.strip('"') not in ("", "null", "NA", "NaN") else np.nan for v in q[1:]])
        V = np.array(rows, "f4")
        ok = np.isfinite(V).mean(1) > .5
        np.savez(c, ids=np.array(ids)[ok], V=V[ok])
    z = np.load(c)
    return [str(k) for k in z["ids"]], z["V"]


def symbols(p):
    out, at = {}, None
    with gzip.open(GENES[p], "rt", encoding="utf8", errors="replace") as h:
        for l in h:
            q = l.rstrip("\r\n").split("\t")
            if at is not None and len(q) > at:
                out[q[0]] = q[at]
            elif q[0] == "ID":
                at = q.index("Gene symbol")
    return out


def damage(kind, n, sym, rng):
    if kind not in SYM:
        return B.damage(kind, n, rng)
    s = [sym.get(k, "") for k in n]
    c = np.where(rng.random(len(n)) < CHANGED)[0]
    for i, j in zip(c, rng.permutation(c)):  # an older or newer gene list: these probes get the symbol of another one
        s[i] = sym.get(n[j], "")
    first = rng.random() < .5
    f = lambda v: (v.split("///")[0] if first else "" if "///" in v else v) or "NA"
    rows = np.array(sorted(range(len(n)), key=lambda i: (f(s[i]).lower(), n[i])))
    bad = sorted(n)
    if kind == "symbol lost":
        out = set(rng.choice(len(bad), int(rng.integers(10, 60)), replace=False).tolist())
        bad = [q for i, q in enumerate(bad) if i not in out]
    return rows[:len(bad)], bad


def run(a):
    g, p, kind, seed = a
    full_speed()
    rng, t0 = np.random.default_rng(seed), time.time()
    n, X = load(g)
    rid, R = load(REF[p])
    sym = symbols(p)
    rows, bad = damage(kind, n, sym, rng)
    X, true = X[rows], [n[i] for i in rows]
    Xc, Rc = W.clean(X), W.clean(R)
    x, y = W.nscore(Xc.mean(1)), W.nscore(Rc.mean(1))
    more = W.by_symbol(bad, sym)
    ref, O = dict(zip(rid, y)), W.orders(bad) | more

    def tool(symbol, sure):
        try:
            return W.repair(X, bad, R, rid, symbol=symbol, sure=sure)
        except Exception as e:  # a crash counts as no names
            print("CRASH", g, kind, repr(e), flush=True)
            return dict(first=[None] * len(X), name=[None] * len(X), prob=np.zeros(len(X)), evidence=np.nan, agree=np.nan, shifts=[], strangers=np.nan)
    r, old = tool(sym, .8), tool(None, .95)
    very = [k if p >= .95 else None for k, p in zip(r["name"], r["prob"])]
    out = {"nothing": bad, "sort by level": B.by_value(Xc, Rc, bad, rid, False), "assignment": B.by_value(Xc, Rc, bad, rid, True), "one shift": B.one_shift(x, ref, O),
           "window by window": B.by_window(x, ref, O), "rowfix of test 1": old["name"], "rowfix, level only": r["first"], "rowfix, very sure": very, "rowfix": r["name"]}
    gene = lambda v: [sym.get(k) or None if k else None for k in v]  # the same score for genes, rows of probes with a gene only
    has = [i for i, k in enumerate(gene(true)) if k]
    tg = gene(true)
    genes = {k: B.score([q[i] for i in has], [tg[i] for i in has]) for k, v in out.items() for q in [gene(v)]}
    return dict(table=g, platform=p, kind=kind, rows=len(X), seed=seed, seconds=round(time.time() - t0), evidence=float(r["evidence"]), strangers=float(r.get("strangers", np.nan)), says_wrong=float(sum(1 - p for k, p in zip(r["name"], r["prob"]) if k) / len(X)), shifts=[list(map(str, q)) for q in r["shifts"]],
                right_wrong={k: B.score(v, true) for k, v in out.items()}, right_wrong_gene=genes)


if __name__ == "__main__":
    mode, workers = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 5
    T, base = (B.PRACTICE, 9_300_000) if mode == "practice" else (TEST, 9_400_000)
    if mode == "look":  # sizes, names and shared samples only
        gsm = {}
        for g in list(TEST) + ["GSE66463"]:
            with gzip.open(D / f"{g}_series_matrix.txt.gz", "rt", encoding="utf8", errors="replace") as h:
                gsm[g] = set(next(l for l in h if l.startswith("!Sample_geo_accession")).rstrip().replace('"', "").split("\t")[1:])
            n, X = load(g)
            p = TEST.get(g, "GPL6244")
            s = symbols(p)
            print(g, p, X.shape, "missing", round(float(np.isnan(X).mean()), 4), "values", np.nanpercentile(X, [1, 50, 99]).round(1), "| names in the correct table", np.isin(n, load(REF[p])[0]).mean().round(3),
                  "| with a gene", round(float(np.mean([bool(s.get(k)) for k in n])), 3), "| names sorted", n == sorted(n), "| shares samples with", [k for k in gsm if k != g and gsm[k] & gsm[g]])
        sys.exit()
    kinds = sys.argv[3].split(",") if len(sys.argv) > 3 and mode == "practice" else KINDS
    jobs = [(g, p, k, base + 100 * i + j) for i, (g, p) in enumerate(T.items()) for j, k in enumerate(KINDS) if k in kinds]
    for g in list(T) + [REF[p] for p in T.values()]:
        load(g)
    F = B.ROOT / f"output/rowfix2_{mode}_2026-12-26.json"
    if mode == "test" and F.exists():
        sys.exit("the test was already run")
    res = []
    with ProcessPoolExecutor(workers) as ex:
        for r in ex.map(run, jobs):
            res.append(r)
            print(f"{r['table']:<10}{r['kind']:<12}{r['seconds']:>4}s evidence {r['evidence']:.2f} says wrong {r['says_wrong']:.3f} |", " | ".join(f"{k} {v[0]:.3f}/{v[1]:.3f}" for k, v in r["right_wrong"].items()), flush=True)
    F.write_text(json.dumps(dict(simulated_mistakes=True, runs=res), indent=1))
