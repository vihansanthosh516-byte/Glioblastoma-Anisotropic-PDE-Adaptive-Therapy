"""Follow-up of the scan leads (rules 2 and 3 of paper/rowfix_scan_rules_2026-12-26.md): rowfix on the full table, then an outside check.
py -3.14 src/rowfix_proof.py <series>      the series numbers are not written here because the owners do not know yet
Result stays local: data/external/rowfix_proof/"""
import gzip
import sys
import time
from pathlib import Path

from rowfix_speed import full_speed

import numpy as np

import rowfix as W
import rowfix_bench as B
import rowfix_scan as S
import rowfix_scan_get as G

P = B.ROOT / "data/external/rowfix_proof"


def table(f):
    ids, rows, title, on = [], [], [], False
    with gzip.open(f, "rt", encoding="utf8", errors="replace") as h:
        for l in h:
            if l.startswith("!Sample_title"):
                title = [q.strip('"') for q in l.rstrip("\r\n").split("\t")[1:]]
            elif l.startswith("!series_matrix_table_begin"):
                on, gsm = True, [q.strip('"') for q in next(h).rstrip("\r\n").split("\t")[1:]]
            elif l.startswith("!series_matrix_table_end"):
                break
            elif on:
                q = l.rstrip("\r\n").split("\t")
                ids.append(q[0].strip('"'))
                rows.append([float(v) if v not in ("", "null", "NA", "NaN") else np.nan for v in q[1:]])
    V = np.array(rows, "f4")
    ok = np.isfinite(V).mean(1) > .5
    return list(np.array(ids)[ok]), V[ok], gsm, title


def reference(g, plat):
    """full table where we have one; else all scan samples of the chip type from other series, as normal scores"""
    if plat in B.REF:
        return B.load(B.REF[plat])
    T = {}
    for h, s, p, _ in G.jobs():
        if p == plat and h != g:
            i, v, _ = S.read(s)
            if len(i) > 30000:
                T[s] = dict(zip(i, W.nscore(v)))
    names = sorted(set.intersection(*[set(t) for t in T.values()]))
    return names, np.array([[t[k] for t in T.values()] for k in names], "f4") + 8


if __name__ == "__main__":
    full_speed()
    g, t0 = sys.argv[1], time.time()
    plat = next(p for h, _, p, _ in G.jobs() if h == g)
    ids, V, gsm, title = table(P / f"{g}_series_matrix.txt.gz")
    # GEO sorts the rows of the big file by name. The order of the lab is kept in the single sample files, and rowfix needs that order.
    first = next(s for h, s, _, _ in G.jobs() if h == g)
    at = {k: i for i, k in enumerate(ids)}
    o = [at[k] for k in S.read(first)[0] if k in at]
    o += sorted(set(range(len(ids))) - set(o))
    ids, V = [ids[i] for i in o], V[o]
    rn, R = reference(g, plat)
    print(g, plat, "table", V.shape, "reference", R.shape, flush=True)
    r = W.repair(V, ids, R, rn, say=True)
    named = np.array([k is not None for k in r["name"]])
    print("named", named.mean().round(4), "| published name kept", r["agree"], "| evidence", r["evidence"], "|", round(time.time() - t0), "s")
    np.savez(P / f"{g}_rowfix.npz", ids=np.array(ids), name=np.array([k or "" for k in r["name"]]), prob=r["prob"], V=V, gsm=np.array(gsm), title=np.array(title))
