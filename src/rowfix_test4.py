"""Fourth rowfix test: the changed rowfix against rowfix as it was in test 3 and simple rivals, on fresh tables. Rules: paper/rowfix_test4_rules_2026-12-29.md
order   the series that test 3 did not reach, in the order that was drawn for test 3
get     downloads them until every chip family has enough tables (entry check as in test 3); the first is the correct table
try     two used tables, to see that everything runs
used    the small-table part on the seven used tables (their files must be in data/external/rowfix_test3)
test    the locked run (once). Finished parts are kept, so a stopped test goes on where it was
judge   applies the rules"""
import json
import subprocess
import sys
import time
import types
from concurrent.futures import ProcessPoolExecutor, as_completed

import rowfix_bench as B  # first: it also limits the math threads
import rowfix_bench2 as B2
import rowfix_bench3 as B3
import rowfix_scan as S
import rowfix_small as SM
import rowfix_test3_pick as P3
import rowfix_vs_mufu as M

import numpy as np

import rowfix as W

ROOT, DAY = B.ROOT, "2026-12-29"
OLD3 = ROOT / "data/external/rowfix_test3"
D4 = ROOT / "data/external/rowfix_test4"
ORDER, LIST, OUT = (ROOT / f"output/rowfix_test4{q}_{DAY}.{e}" for q, e in (("_order", "tsv"), ("_tables", "tsv"), ("", "json")))
BEFORE = "d310d7712726ed5a3623db575394998d0451a3e1"  # rowfix as in locked test 3
WANT = {"GPL570": 7, "GPL96": 5, "GPL10558": 7, "GPL6244": 5}   # with the correct table; the two small families have only 5 series left
SMALL = ("none", "slip", "slips on both sides", "resort", "resort, many names lost", "moved block", "random")
FIX = SMALL[1:-1]
WHOLE = ("symbol", "slip", "hidden", "random")
COPY = ("symbol", "resort")
SIZE, REPEATS = 1000, 3


def folder(d):
    B2.D = B.G = B3.D = P3.D = d
    B2.GENES = {p: d / f"{q}.annot.gz" for p, q in dict(GPL570="GPL570", GPL96="GPL96", GPL571="GPL96", GPL10558="GPL10558", GPL6244="GPL6244").items()}


def order():
    J = [l.split("\t") for l in P3.ORDER.read_text(encoding="utf8").splitlines()]
    seen = {l.split("\t")[1] for l in P3.LIST.read_text(encoding="utf8").splitlines()[1:]}
    out = ["\t".join(J[0])]
    for f in WANT:
        L = [q for q in J[1:] if q[0] == f]
        out += ["\t".join(q) for q in L[max(i for i, q in enumerate(L) if q[2] in seen) + 1:]]
    ORDER.write_text("\n".join(out) + "\n", encoding="utf8")
    print(len(out) - 1, "series left")


def get():
    folder(D4)
    D4.mkdir(parents=True, exist_ok=True)
    for p in P3.GENES:
        u = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{p[:-3] + 'nnn' if len(p) > 6 else 'GPLnnn'}/{p}/annot/{p}.annot.gz"
        assert P3.fetch(u, D4 / f"{p}.annot.gz"), p
    J, lines, total = [l.split("\t") for l in ORDER.read_text(encoding="utf8").splitlines()[1:]], ["use\tseries\tplatform\tsamples\tbytes"], 0
    for f, want in WANT.items():
        todo, have, lev, why = [(q[2], q[3]) for q in J if q[0] == f], [], {}, dict(file=0, shared=0, small=0, entry=0)
        while True:
            while len(have) < want and todo:
                g, p = todo.pop(0)
                if not P3.fetch(P3.url(g), D4 / f"{g}_series_matrix.txt.gz"):
                    why["file"] += 1
                    continue
                if any(P3.samples(g) & P3.samples(k) for k, _ in have):
                    why["shared"] += 1
                    continue
                n, V = B2.load(g)
                if len(n) < 5000 or len(set(n)) < len(n) or V.shape[1] < 12:
                    why["small"] += 1
                    continue
                lev[g] = dict(zip(n, W.nscore(W.clean(V).mean(1)).tolist()))
                have.append((g, p))
            tabs = list(lev.items())
            fit = {g: S.screen(list(lev[g]), np.array(list(lev[g].values())), S.usual(tabs, {g}), sorted(set().union(*lev.values()))) for g, _ in have}
            bad = [g for g, r in fit.items() if r["kind"] != "fits"]
            if not bad:
                break
            w = min(bad, key=lambda g: fit[g].get("fit", -1))
            have = [q for q in have if q[0] != w]
            del lev[w]
            why["entry"] += 1
        print(f, "taken", len(have), "| left out:", why, flush=True)  # tables that do not pass are not named: see the scan rules
        assert len(have) >= 3, "not enough tables"
        for i, (g, p) in enumerate(have):
            s = (D4 / f"{g}_series_matrix.txt.gz").stat().st_size
            total += s
            lines.append(f"{'test' if i else 'reference'}\t{g}\t{p}\t{B2.load(g)[1].shape[1]}\t{s}")
    LIST.write_text("\n".join(lines) + "\n", encoding="utf8")
    print("\n".join(lines), "\nMB", round(total / 1e6, 1))


def before():
    m = types.ModuleType("rowfix_before")
    m.__file__ = W.__file__
    code = subprocess.run(["git", "show", f"{BEFORE}:src/rowfix.py"], cwd=ROOT, capture_output=True, text=True, encoding="utf8", check=True).stdout
    exec(compile(code.replace("cache=True", "cache=False"), "rowfix_before", "exec"), m.__dict__)
    return m


def damage(kind, n, rng):
    if kind == "resort":  # 0 to 8 names lost. B.damage loses up to 79, which is a lot for 1,000 rows
        o = [q for q in W.orders(n).values() if np.mean([a == b for a, b in zip(q, n)]) < .5]
        out = set(rng.choice(len(n), rng.integers(0, 9), replace=False).tolist())
        bad = [q for i, q in enumerate(o[rng.integers(len(o))]) if i not in out]
        return np.arange(len(bad)), bad
    return SM.damage("resort" if kind.startswith("resort") else kind, n, rng)


def tools(X, bad, R, rid, old, crash, **k):
    out = {}
    for name, m in (("rowfix", W), ("rowfix before", old)):
        try:
            out[name] = m.repair(X, bad, R, rid, sure=.8, **k)["name"]
        except Exception as e:  # a crash counts as no names, and is reported
            crash.append(name + " " + repr(e))
            out[name] = [None] * len(X)
    return out


def small(job):
    """1,000 rows of a table. The correct table is whole, and its rows are in random order, so that it does not show the right order"""
    g, ref, what, seed = job
    old, crash, runs, t0 = before(), [], [], time.time()
    n0, X0 = B2.load(g)
    rid, R = B2.load(ref)
    X0, R = W.clean(X0), W.clean(R)
    level = dict(zip(rid, R.mean(1).tolist()))
    keep = [i for i, q in enumerate(n0) if q in level]
    for s in range(REPEATS):
        rng = np.random.default_rng(seed + s)
        k = [keep[i] for i in np.sort(np.argsort(-X0[keep].std(1))[:SIZE] if what == "most varying" else rng.choice(len(keep), SIZE, replace=False))]
        n, X, p = [n0[i] for i in k], X0[k], rng.permutation(len(rid))
        ids, Rs = [rid[i] for i in p], R[p]
        at = {q: i for i, q in enumerate(ids)}
        for kind in SMALL:
            rows, bad = damage(kind, n, rng)
            V, true, O = X[rows], [n[i] for i in rows], W.orders(bad)
            x, y = W.nscore(V.mean(1)), dict(zip(n, W.nscore(np.array([level[q] for q in n]))))
            plates = [M.mufu(B3.groups(V), B3.groups(Rs), list(o), at, M.helped) for o in O.values()]
            out = tools(V, bad, Rs, ids, old, crash) | {"window by window": B.by_window(x, y, O), "one shift": B.one_shift(x, y, O), "nothing": bad,
                                                        "MuFu, all name orders and mean values": max(plates, key=lambda v: sum(q is not None for q in v))}
            runs.append(dict(kind=kind, repeat=s, scores={a: B.score(list(b) + [None] * (len(true) - len(b)), true) for a, b in out.items()}))
    return dict(part="small", table=g, rows=what, seed=seed, crash=crash, runs=runs, seconds=round(time.time() - t0))


def whole(job):
    g, p, ref, kind, seed = job
    old, crash, t0 = before(), [], time.time()
    B2.symbols(p)
    true, X, bad = M.make(g, p, kind, seed)
    rid, R = B2.load(ref)
    sym = B2.symbols(p)
    out = {"other lab": tools(X, bad, R, rid, old, crash, symbol=sym)}
    if kind in COPY:
        o = sorted(range(len(true)), key=lambda i: true[i])
        out["exact copy"] = tools(X, bad, W.clean(X)[o], [true[i] for i in o], old, crash, symbol=sym)
    return dict(part="whole", table=g, kind=kind, seed=seed, crash=crash, same_names=out["other lab"]["rowfix"] == out["other lab"]["rowfix before"],
                scores={a: {b: B.score(v, true) for b, v in q.items()} for a, q in out.items()}, seconds=round(time.time() - t0))


def jobs(T):
    a = [(small, (g, r, w, 9_800_000 + 100 * i + 10 * j)) for i, (g, p, r) in enumerate(T) for j, w in enumerate(("most varying", "by chance"))]
    return a + [(whole, (g, p, r, k, 9_900_000 + 100 * i + j)) for i, (g, p, r) in enumerate(T) for j, k in enumerate(dict.fromkeys(WHOLE + COPY))]


def go(T, part, workers=4):
    part.mkdir(parents=True, exist_ok=True)
    f = lambda q: part / f"{q[1][-1]}.json"
    J = jobs(T)
    with ProcessPoolExecutor(workers) as ex:
        h = {ex.submit(*q): q for q in J if not f(q).exists()}
        for k in as_completed(h):
            r = k.result()
            f(h[k]).write_text(json.dumps(r))
            print("done", r["part"], r["seconds"], "s", flush=True)  # no result is shown before the end
    return [json.loads(f(q).read_text()) for q in J]


def judge(runs):
    pick = lambda n: np.random.default_rng(4).integers(0, n, (10000, n))
    S1, S2 = [r for r in runs if r["part"] == "small"], [r for r in runs if r["part"] == "whole"]
    T = list(dict.fromkeys(r["table"] for r in S1))

    def lead(V, a="rowfix"):
        """V: method -> table x (right, wrong). Lead of a over every other method, 95% interval over tables"""
        net, out = {m: v[:, 0] - v[:, 1] for m, v in V.items()}, {}
        for m, v in V.items():
            d = net[a] - net[m]
            out[m] = dict(right=v[:, 0].mean(), wrong=v[:, 1].mean(), rowfix_higher_by=d.mean(), ci95=np.quantile(d[pick(len(d))].mean(1), [.025, .975]).tolist())
        return out

    def smalls(what, kinds):
        A = {r["table"]: r["runs"] for r in S1 if r["rows"] == what}
        return {m: np.array([np.mean([np.mean([q["scores"][m] for q in A[t] if q["kind"] == k], 0) for k in kinds], 0) for t in T]) for m in S1[0]["runs"][0]["scores"]}

    def wholes(ref, kinds):
        A = {(r["table"], r["kind"]): r["scores"][ref] for r in S2 if ref in r["scores"]}
        return {m: np.array([np.mean([A[t, k][m] for k in kinds], 0) for t in T]) for m in ("rowfix", "rowfix before")}

    vary, chance = lead(smalls("most varying", FIX)), lead(smalls("by chance", FIX))
    big, copy = lead(wholes("other lab", WHOLE[:-1])), lead(wholes("exact copy", COPY))
    rivals = [m for m in vary if m != "rowfix"]
    clean = np.concatenate([smalls(w, ("none",))["rowfix"][:, 1] for w in ("most varying", "by chance")])
    rand = max([sum(q["scores"]["rowfix"]) for r in S1 for q in r["runs"] if q["kind"] == "random"] + [sum(r["scores"]["other lab"]["rowfix"]) for r in S2 if r["kind"] == "random"])
    best = min(rivals, key=lambda m: vary[m]["rowfix_higher_by"])
    rules = {"1a_most_varying_clearly_above_every_rival": all(vary[m]["ci95"][0] > 0 for m in rivals), "1b_at_least_0.05_above_the_best_rival": vary[best]["rowfix_higher_by"] >= .05,
             "2_most_varying_at_most_3pct_wrong": vary["rowfix"]["wrong"] <= .03, "3_by_chance_not_more_than_0.02_below_before": chance["rowfix before"]["ci95"][0] > -.02,
             "4_whole_tables_not_more_than_0.005_below_before": big["rowfix before"]["ci95"][0] > -.005,
             "5a_no_mistake_at_most_1pct_wrong_on_average_and_3pct_in_each_table": clean.mean() <= .01 and clean.max() <= .03, "5b_random_order_at_most_1pct_named_in_each_run": rand <= .01}
    second = {"exact_copy_clearly_above_before": copy["rowfix before"]["ci95"][0] > 0, "exact_copy_at_least_90pct_right": copy["rowfix"]["right"] >= .9}
    A = {r["table"]: r["runs"] for r in S1 if r["rows"] == "most varying"}
    silent = [t for t in T if np.mean([sum(q["scores"]["rowfix"]) for q in A[t] if q["kind"] in FIX]) < .1]
    kinds = {w: {k: {m: v.mean(0).tolist() for m, v in smalls(w, (k,)).items()} for k in SMALL} for w in ("most varying", "by chance")}
    return dict(tables=len(T), rules={k: bool(v) for k, v in rules.items()}, PASS=bool(all(rules.values())), second={k: bool(v) for k, v in second.items()}, best_rival=best, most_varying=vary, by_chance=chance,
                whole_tables=big, exact_copy=copy, same_names_whole=[sum(r["same_names"] for r in S2), len(S2)], silent_tables=len(silent), per_kind=kinds,
                clean_worst=float(clean.max()), random_most_named=float(rand), crashes=[c for r in runs for c in r["crash"]])


def show(s):
    for k in ("most_varying", "by_chance", "whole_tables", "exact_copy"):
        print(k)
        for m, r in s[k].items():
            print(f"  {m:<40} right {r['right']:.3f} wrong {r['wrong']:.3f} | rowfix higher by {r['rowfix_higher_by']:.3f} ({r['ci95'][0]:.3f} to {r['ci95'][1]:.3f})")
    print({k: v for k, v in s.items() if k in ("tables", "rules", "second", "best_rival", "same_names_whole", "silent_tables", "clean_worst", "random_most_named", "crashes")}, "\n" + ("PASS" if s["PASS"] else "FAIL"))


def fresh():
    L, ref, out = [l.split("\t") for l in LIST.read_text(encoding="utf8").splitlines()[1:]], None, []
    for use, g, p, *_ in L:
        if use == "reference":
            ref = g
        else:
            out.append((g, p, ref))
    return out


if __name__ == "__main__":
    a = sys.argv[1]
    if a in ("order", "get"):
        {"order": order, "get": get}[a]()
    if a == "try":
        folder(OLD3)
        show(judge(go([("GSE63037", "GPL571", "GSE202221"), ("GSE100534", "GPL6244", "GSE108998")], ROOT / "data/external/rowfix_test4_try")))
    if a == "used":
        folder(OLD3)
        with ProcessPoolExecutor(4) as ex:
            runs = list(ex.map(small, [(g, r, w, 9_600_000 + 100 * i + 10 * j) for i, (g, r) in enumerate(SM.G.TABLES.items()) for j, w in enumerate(("most varying", "by chance"))]))
        (ROOT / f"output/rowfix_test4_used_tables_{DAY}.json").write_text(json.dumps(runs, indent=1))
        for r in runs:
            print(r["table"], r["rows"], {m: np.mean([q["scores"][m] for q in r["runs"] if q["kind"] in FIX], 0).round(3).tolist() for m in ("rowfix", "rowfix before", "window by window")}, r["crash"])
    if a == "test":
        if OUT.exists():
            sys.exit("the test was already run")
        folder(D4)
        runs = go(fresh(), D4 / "test_parts")
        OUT.write_text(json.dumps(dict(simulated_mistakes=True, runs=runs), indent=1))
    if a in ("test", "judge"):
        d = json.loads(OUT.read_text())
        d["summary"] = judge(d["runs"])
        OUT.write_text(json.dumps(d, indent=1))
        show(d["summary"])
