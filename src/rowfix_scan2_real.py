"""Real mistakes (not made by us): rowfix and the simple rivals on the same published tables, scored row by row against the lab's own raw file.
True name of a row: the raw row whose ranks in up to 6 samples are nearest. Rows without one clear nearest raw row are not scored. No method sees the raw file.
python3 src/rowfix_scan2_real.py <series> <chip> ...      Result stays local (series numbers): data/external/rowfix_scan2/real/
python3 src/rowfix_scan2_real.py count                    Means without series numbers: output/rowfix_scan2_real_2026-12-31.json"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import rowfix_scan2_check as K  # first: it also limits the math threads

import numpy as np
from scipy.stats import rankdata

import rowfix as W
import rowfix_bench as B
import rowfix_bench3 as B3
import rowfix_vs_mufu as M

Q, OUT = K.Q, K.Q.D / "real"


def table(g, p):
    S = Q.family(g, p, 40)
    S = [s for s in S if s[1] == S[0][1]]
    return S[0][1], W.clean(np.array([s[2] for s in S], "f4").T), np.array([s[2] for s in S]).T


def truth(names_by_rowfix, V, raw, R, most=6):
    """raw row of each table row, or None. rowfix's names are used only to see which raw column belongs to which sample"""
    at = {k: j for j, k in enumerate(raw)}
    rows = [j for j, k in enumerate(names_by_rowfix) if k in at]
    C = np.array([[K.corr(V[rows, s], R[[at[names_by_rowfix[j]] for j in rows], k]) for k in range(R.shape[1])] for s in range(min(most, V.shape[1]))])
    col, fit = C.argmax(1), C.max(1)
    use = [s for s in range(len(col)) if fit[s] > .99]
    if not use:
        return None, fit
    # ranks in the table and in the raw file are made alike: a raw value gets the rank it has among the raw values of the whole file, scaled by the share of rows kept
    from scipy.spatial import cKDTree
    a = np.array([rankdata(V[:, s]) / len(V) for s in use]).T
    b = np.array([np.searchsorted(np.sort(R[[at[names_by_rowfix[j]] for j in rows], col[s]]), R[:, col[s]], "right") / len(rows) for s in use]).T
    d, i = cKDTree(b).query(a, 2)
    sure = (d[:, 0] < .01) & (d[:, 1] > 3 * d[:, 0] + 1e-4)
    return [raw[i[j, 0]] if sure[j] else None for j in range(len(a))], fit


def one(a):
    g, p = a
    f = OUT / f"{g}.json"
    if f.exists():
        return json.loads(f.read_text())
    t0 = time.time()
    names, X, V = table(g, p)
    A, O = K.helpers(p, g), W.orders(names)
    out = {"rowfix, several labs": W.repair_many(X, names, A)["name"], "rowfix, one lab": W.repair(X, names, A[0][1], A[0][0])["name"], "published names": list(names)}
    ids, P, _ = W.pool(A)
    x, y, at = W.nscore(X.mean(1)), dict(zip(ids, W.nscore(P.mean(1)))), {k: j for j, k in enumerate(ids)}
    out["window by window"], out["one shift"] = B.by_window(x, y, O), B.one_shift(x, y, O)
    if X.shape[1] > 1:
        out["MuFu (our copy)"] = max([M.mufu(B3.groups(X), B3.groups(P), list(o), at, M.helped) for o in O.values()], key=lambda v: sum(q is not None for q in v))
    q = next(q for q in K.raw_files(g) if "non" in q.lower() and ".txt" in q)
    raw, R, cols = K.raw_table(g, q, p)
    t, fit = truth(out["rowfix, several labs"], V, raw, R)
    r = dict(series=g, chip=p, rows=len(names), samples=X.shape[1], fit=[float(v) for v in fit], seconds=round(time.time() - t0))
    if t:
        k = [j for j, n in enumerate(t) if n]
        r |= dict(scored=len(k), **{m: [float(np.mean([v[j] is not None and v[j] == t[j] for j in k])), float(np.mean([v[j] is not None and v[j] != t[j] for j in k]))] for m, v in out.items() if len(v) == len(names)})
    OUT.mkdir(exist_ok=True)
    f.write_text(json.dumps(r, indent=1))
    return r


if __name__ == "__main__":
    a = sys.argv[1:]
    with ProcessPoolExecutor(3, initializer=K.full_speed) as ex:
        for r in ex.map(one, list(zip(a[::2], a[1::2]))):
            print({k: (np.round(v, 4).tolist() if isinstance(v, list) else v) for k, v in r.items()}, flush=True)
