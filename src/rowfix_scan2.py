"""Second scan for names on the wrong rows: public tables of ALL diseases, random series of several chips.
Rules: paper/rowfix_scan2_rules_2026-12-31.md. Step 1 reads the series matrix (rows sorted by name, small). Step 2 reads the first samples of the
family file (rows in the lab's own order) for every series whose levels do not fit. Nothing is written to the repo: results go to data/external/rowfix_scan2 (not in git).
python3 src/rowfix_scan2.py practice | ref | step1 N | step2 | count"""
import io
import json
import os
import re
import sys
import time
import zlib

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import urllib.error
import urllib.request
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import rowfix as W
import rowfix_scan as S
from rowfix_speed import full_speed

D = S.ROOT / "data/external/rowfix_scan2"
CHIPS = ("GPL10558", "GPL6947", "GPL6884", "GPL570", "GPL96", "GPL571", "GPL6244")
BASE, MAXB, NREF = "https://ftp.ncbi.nlm.nih.gov/geo", 40e6, 25
STOP = .5  # a sample whose levels have a correlation under this with the usual levels goes to step 2


def series(p):
    f = D / f"{p}.series"
    if not f.exists():
        u = f"{BASE}/platforms/{p[:-3] + 'nnn' if len(p) > 6 else 'GPLnnn'}/{p}/soft/{p}_family.soft.gz"
        with urllib.request.urlopen(urllib.request.Request(u, headers={"Range": "bytes=0-3000000"}), timeout=120) as h:
            t = zlib.decompressobj(31).decompress(h.read()).decode("utf8", "replace")
        f.write_text("\n".join(re.findall(r"^!Platform_series_id = (GSE\d+)", t, re.M)) + "\n")
    L = f.read_text().split()
    return [L[i] for i in np.random.default_rng(20261231).permutation(len(L))]


def lines(u, most):
    """lines of a gz file on the server, read while it comes in; stops after `most` packed bytes"""
    d, rest, n = zlib.decompressobj(31), b"", 0
    with urllib.request.urlopen(u, timeout=60) as h:
        while b := h.read(1 << 18):
            n += len(b)
            while b:
                q = (rest + d.decompress(b)).split(b"\n")
                rest = q.pop()
                yield from q
                b = d.unused_data
                if d.eof:
                    d = zlib.decompressobj(31)
                else:
                    b = b""
            if n > most:
                return
    if rest:
        yield rest


def number(q):
    try:
        return float(q)
    except ValueError:
        return np.nan


def matrix(g, p):
    """names, 3 samples (first, middle, last), head of the series matrix; rows are sorted by name"""
    for f in (f"{g}_series_matrix", f"{g}-{p}_series_matrix"):
        u = f"{BASE}/series/{g[:-3]}nnn/{g}/matrix/{f}.txt.gz"
        try:
            with urllib.request.urlopen(urllib.request.Request(u, method="HEAD"), timeout=60) as h:
                if int(h.headers["Content-Length"]) > MAXB:
                    return None, None, "too big"
            break
        except urllib.error.HTTPError as e:
            if e.code != 404:
                raise
    else:
        return None, None, "no file"
    ids, v, at, head = [], [], None, {}
    for l in lines(u, MAXB):
        if at is None:
            if l.startswith(b"!Sample_geo_accession"):
                head["gsm"] = re.findall(r"GSM\d+", l.decode())
            elif l.startswith(b'"ID_REF"'):
                n = l.count(b"\t")
                at = sorted({1, (n + 1) // 2, n})
        elif l.startswith(b"!series_matrix_table_end"):
            break
        else:
            q = l.decode("utf8", "replace").replace('"', "").split("\t")
            if len(q) > at[-1]:
                ids.append(q[0])
                v.append([number(q[i]) for i in at])
    head["samples"] = len(head.get("gsm", []))
    return ids, np.array(v, float).reshape(len(ids), len(at or [1])), head


def family(g, p, want=3, most=1.5e9):
    """first `want` samples of chip p, in the lab's own row order"""
    out, name, chip, col, ids, v = [], None, None, None, [], []
    for l in lines(f"{BASE}/series/{g[:-3]}nnn/{g}/soft/{g}_family.soft.gz", most):
        if col is not None:
            if l.startswith(b"!sample_table_end"):
                if chip == p:
                    out.append((name, ids, np.array(v)))
                col, ids, v = None, [], []
                if len(out) == want:
                    break
            elif col == -1:
                c = l.decode("utf8", "replace").rstrip("\r").split("\t")
                col = c.index("VALUE") if "VALUE" in c else 1
            elif chip == p:
                q = l.decode("utf8", "replace").rstrip("\r").split("\t")
                x = number(q[col]) if len(q) > col else np.nan
                if np.isfinite(x):
                    ids.append(q[0])
                    v.append(x)
        elif l.startswith(b"^SAMPLE"):
            name = l.decode().split("=")[1].strip()
        elif l.startswith(b"!Sample_platform_id"):
            chip = l.decode().split("=")[1].strip()
        elif l.startswith(b"!sample_table_begin"):
            col = -1
    return out


def usual(p):
    return dict(json.loads((D / f"{p}.ref.json").read_text()))


def ref(p):
    """usual level of each probe: median over the first NREF random series whose samples are not centred and agree with at least half of the others"""
    T = []
    for g in series(p):
        try:
            i, v, h = matrix(g, p)
        except (OSError, zlib.error):
            continue
        if not i or len(i) < 15000 or not v.shape[1]:
            continue
        x = v[:, 0]
        ok = np.isfinite(x)
        if ok.sum() < 15000 or (x[ok] < 0).mean() > .2 or len(np.unique(x[ok])) < 1000:
            continue
        T.append(dict(zip(np.array(i)[ok].tolist(), W.nscore(x[ok]).tolist())))
        if len(T) == NREF + 5:
            break
    names = sorted(set().union(*T))
    M = np.array([[t.get(k, np.nan) for k in names] for t in T])
    C = np.ma.corrcoef(np.ma.masked_invalid(M)).filled(0)
    good = np.where(np.median(C, 1) > .6)[0][:NREF]
    M = M[good]
    ok = np.isfinite(M).sum(0) >= len(good) / 2
    (D / f"{p}.ref.json").write_text(json.dumps(list(zip(np.array(names)[ok].tolist(), np.nanmedian(M[:, ok], 0).tolist()))))
    return p, len(T), len(good), int(ok.sum())


def look(ids, v, p, full):
    """one sample: how the levels fit, and (full) whether stretches fit at another place"""
    if p not in REF:
        REF[p] = usual(p)
    r = REF[p]
    ok = np.isfinite(v)
    ids, v = np.array(ids)[ok].tolist(), v[ok]
    both = [i for i, k in enumerate(ids) if k in r]
    if len(both) < 5000:
        return dict(kind="too few rows", rows=len(both))
    neg, kinds = float((v < 0).mean()), len(np.unique(v))
    if full:
        return dict(S.screen(ids, v, r, sorted(r)), negative=neg, values=kinds)
    x, y = W.nscore(v[both]), W.nscore(np.array([r[ids[i]] for i in both]))
    w = np.array([(W.Z(x[a:a + 400]) * W.Z(y[a:a + 400])).mean() for a in range(0, len(x) - 399, 200)])
    return dict(kind="", rows=len(both), fit=float((W.Z(x) * W.Z(y)).mean()), low=float((w < max(.4, np.median(w) - .25)).mean()), negative=neg, values=kinds)


REF = {}


def step1(a):
    g, p = a
    for t in range(3):
        try:
            i, v, h = matrix(g, p)
            break
        except (OSError, zlib.error, ValueError) as e:
            why = type(e).__name__
            time.sleep(2 + 5 * t)
    else:
        return dict(series=g, chip=p, state="error " + why)
    if i is None:
        return dict(series=g, chip=p, state=h)
    if not len(i):
        return dict(series=g, chip=p, state="empty table")
    return dict(series=g, chip=p, state="read", samples=h["samples"], look=[look(i, v[:, j], p, False) for j in range(v.shape[1])])


def step2(a):
    g, p = a
    for t in range(3):
        try:
            return dict(series=g, chip=p, look=[dict(sample=s, **look(i, v, p, True)) for s, i, v in family(g, p)])
        except (OSError, zlib.error) as e:
            why = type(e).__name__
            time.sleep(5)
    return dict(series=g, chip=p, look=[], state="error " + why)


def checkable(q):
    """levels can be compared: enough rows and values, not centred and not ratios to a control"""
    return q.get("rows", 0) >= 5000 and q["kind"] == "" and q["negative"] < .2 and q["values"] >= 1000


def limits(R):
    """per chip: a fit under 0.5, or 0.25 under the middle sample of the chip, is poor"""
    f = {}
    for r in R:
        f.setdefault(r["chip"], []).extend(q["fit"] for q in r.get("look", []) if checkable(q))
    return {p: max(STOP, float(np.median(v)) - .25) for p, v in f.items()}


def flagged(r, lim):
    """in any looked-at sample: a poor fit or many poor windows"""
    return any(checkable(q) and (q["fit"] < lim[r["chip"]] or q["low"] > .3) for q in r.get("look", []))


def many(f, todo, out, n):
    t0, done = time.time(), set()
    if out.exists():
        done = {(r["series"], r["chip"]) for r in map(json.loads, out.read_text().splitlines())}
    todo = [a for a in todo if a not in done]
    with ProcessPoolExecutor(n, initializer=full_speed) as ex, open(out, "a") as h:
        for i, r in enumerate(ex.map(f, todo, chunksize=2)):
            h.write(json.dumps(r) + "\n")
            h.flush()
            if i % 100 == 99:
                print(i + 1, "of", len(todo), round(time.time() - t0), "s", flush=True)
    print("done", len(todo), round(time.time() - t0), "s")


def main():
    D.mkdir(parents=True, exist_ok=True)
    w = sys.argv[1]
    if w == "ref":
        for p in CHIPS:
            series(p)
        with ProcessPoolExecutor(4) as ex:
            for r in ex.map(ref, [p for p in CHIPS if not (D / f"{p}.ref.json").exists()]):
                print(r, flush=True)
    elif w == "step1":
        n = int(sys.argv[2])
        many(step1, [(g, p) for p in CHIPS for g in series(p)[:n]], D / "step1.jsonl", 6)
    elif w == "step2":
        R = [json.loads(l) for l in (D / "step1.jsonl").read_text().splitlines()]
        lim = limits(R)
        many(step2, [(r["series"], r["chip"]) for r in R if flagged(r, lim)], D / "step2.jsonl", 4)


if __name__ == "__main__":
    main()
