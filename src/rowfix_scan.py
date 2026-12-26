"""Scan of public tables for names on the wrong rows, one sample at a time (fast first check, not a repair).
py -3.14 src/rowfix_scan.py dev | scan [workers]      Rules: paper/rowfix_scan_rules_2026-12-26.md
Reference: usual level of each probe = median over other series (one sample per series), never the checked series itself.
Windows of 400 rows: does the sample fit the reference under the given names? If not, does another place in a name order fit much better?"""
import gzip
import json
import os
import sys
import time
import warnings

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "1")
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import rowfix as W
from rowfix_speed import full_speed

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "data/external/rowfix_scan"
OUT = ROOT / "output/rowfix_scan_2026-12-26.json"
FAMILY = {"GPL570": "affy", "GPL96": "affy", "GPL97": "affy", "GPL571": "affy", "GPL10558": "illumina", "GPL6947": "illumina", "GPL6884": "illumina"}
WIN, GAIN, FIT, NEED, MOST = 400, .25, .4, 3, 80  # MOST: search at most this many windows, spread evenly


def read(s):
    """names and values of one sample file, in file order; also the share of negative values"""
    ids, v = [], []
    with gzip.open(D / f"{s}.txt.gz", "rt", encoding="utf8", errors="replace") as h:
        for l in h:
            if l.startswith("!sample_table_begin"):
                break
        c = next(h).rstrip("\r\n").split("\t").index("VALUE")
        for l in h:
            if l.startswith("!sample_table_end"):
                break
            q = l.rstrip("\r\n").split("\t")
            try:
                f = float(q[c])
            except (ValueError, IndexError):
                continue
            if np.isfinite(f):
                ids.append(q[0])
                v.append(f)
    v = np.array(v)
    return ids, v, float((v < 0).mean()) if len(v) else np.nan


def screen(ids, v, ref, alln):
    """ref: probe -> usual level. alln: all names of the platform. Returns fit and the shifts that explain windows better than the given names"""
    keep = [i for i, k in enumerate(ids) if k in ref]
    if len(keep) < 5 * WIN:
        return dict(rows=len(keep), kind="too few rows")
    ids, x = [ids[i] for i in keep], W.nscore(v[keep])
    lev = np.array([ref[k] for k in ids])
    s = np.sort(lev)
    y = W.nscore(lev)
    val = dict(zip(ids, y))
    for k in alln:
        if k in ref and k not in val:
            val[k] = float(W.norm.ppf(np.clip((np.searchsorted(s, ref[k]) + .5) / len(s), .5 / len(s), 1 - .5 / len(s))))
    a = np.arange(0, len(x) - WIN + 1, WIN // 2)
    r0 = np.array([(W.Z(x[i:i + WIN]) * W.Z(y[i:i + WIN])).mean() for i in a])
    med = float(np.median(r0))
    low = np.where((r0 < med - GAIN) | (r0 < FIT))[0]
    out = dict(rows=len(x), fit=float((W.Z(x) * W.Z(y)).mean()), window_fit=med, low_windows=float(len(low) / len(a)), shifts=[])
    if len(low):
        low = low[np.unique(np.linspace(0, len(low) - 1, min(len(low), MOST)).astype(int))]
        O = W.orders(ids)
        if len(set(ids)) < .999 * len(val):
            O |= {"all " + k: q for k, q in W.orders([k for k in alln if k in val]).items() if k != "given"}
        hit = {}
        for o, names in O.items():
            r = np.array([val[k] for k in names])
            L, m = 1 << int(np.ceil(np.log2(len(r) + WIN))), len(r)
            c1, c2 = np.concatenate([[0], np.cumsum(r)]), np.concatenate([[0], np.cumsum(r ** 2)])
            sd = np.sqrt(np.maximum((c2[WIN:] - c2[:-WIN]) / WIN - ((c1[WIN:] - c1[:-WIN]) / WIN) ** 2, 1e-2))
            F = np.fft.rfft(r, L)
            for w in low:
                c = np.fft.irfft(F * np.conj(np.fft.rfft(W.Z(x[a[w]:a[w] + WIN]), L)), L)[:m - WIN + 1] / WIN / sd
                j = int(np.argmax(c))
                if c[j] >= FIT and c[j] >= r0[w] + GAIN:
                    hit.setdefault(o, []).append((j - int(a[w]), int(a[w]), float(c[j]), float(r0[w])))
        for o, h in hit.items():
            h.sort()
            while h:
                d = np.array([q[0] for q in h])
                n = [int(((d >= c) & (d <= c + 200)).sum()) for c in d]
                i = int(np.argmax(n))
                g = [q for q in h if d[i] <= q[0] <= d[i] + 200]
                if len(g) >= NEED:
                    out["shifts"].append(dict(order=o, shift=int(np.median([q[0] for q in g])), windows=len(g), first=min(q[1] for q in g), last=max(q[1] for q in g) + WIN,
                                              fit_there=float(np.median([q[2] for q in g])), fit_given=float(np.median([q[3] for q in g]))))
                h = [q for q in h if not d[i] <= q[0] <= d[i] + 200]
        out["shifts"].sort(key=lambda q: -q["windows"])
    out["kind"] = "suspect" if out["shifts"] else "strange" if out["low_windows"] > .3 or out["fit"] < .5 else "fits"
    return out


def usual(tabs, leave):
    """tabs: list of (series, dict name -> normal score). Median over series other than `leave`, one sample per series; at least 2 series"""
    seen, use = set(), []
    for g, t in tabs:
        if g not in leave and g not in seen:
            seen.add(g)
            use.append(t)
    names = sorted(set().union(*use)) if use else []
    at = {k: i for i, k in enumerate(names)}
    M = np.full((len(names), len(use)), np.nan, "f4")
    for j, t in enumerate(use):
        M[[at[k] for k in t], j] = np.fromiter(t.values(), "f4", len(t))
    ok = np.isfinite(M).sum(1) >= min(2, len(use))
    return dict(zip(np.array(names)[ok].tolist(), np.nanmedian(M[ok], 1).tolist())) if len(names) else {}


def dev():
    full_speed()
    import rowfix_bench as B
    T = {g: B.load(g) for g in ("GSE5281", "GSE50161", "GSE100935", "GSE7696", "GSE87823")}
    tab = lambda g: dict(zip(T[g][0], W.nscore(W.clean(T[g][1])[:, 0]).tolist()))
    tabs = [(g, tab(g)) for g in T]
    rng = np.random.default_rng(1)
    for g in T:
        n, V = T[g]
        ref, V = usual(tabs, {g}), W.clean(V)
        print(g, "clean", [{k: screen(n, V[:, j], ref, sorted(n))[k] for k in ("kind", "fit", "low_windows")} for j in rng.choice(V.shape[1], 3, replace=False)], flush=True)
        for kind in B.KINDS[1:]:
            rows, bad = B.damage(kind, n, rng)
            t0 = time.time()
            r = screen(list(bad), V[rows][:, int(rng.integers(V.shape[1]))], ref, sorted(n))
            wrong = np.mean([n[i] != b for i, b in zip(rows, bad)])
            print(f"   {kind:<7} wrong names {wrong:.2f} -> {r['kind']}, fit {r['fit']:.2f}, low {r['low_windows']:.2f}, shifts {len(r['shifts'])}, {time.time() - t0:.1f} s", flush=True)
    z = np.load(ROOT / "data/external/integration_rembrandt/rna_table.npz", allow_pickle=True)
    n, V = [str(k) for k in z["ids"]], W.clean(z["V"])
    for j in (0, 200, 400):
        r = screen(n, V[:, j], usual(tabs, set()), sorted(n))
        print("REMBRANDT", {k: r[k] for k in ("kind", "fit", "low_windows")}, r["shifts"][:3])


def job(a):
    fam, group = a
    J = [j for j in JOBS if FAMILY.get(j[2], j[2]) == fam]
    T = {s: read(s) for _, s, _, _ in J}
    good = [j for j in J if len(T[j[1]][0]) > 5 * WIN]
    tabs = [(g, dict(zip(T[s][0], W.nscore(T[s][1]).tolist()))) for g, s, _, _ in good]
    alln = {p: sorted(set().union(*[T[s][0] for _, s, q, _ in good if q == p])) for p in {j[2] for j in J}}
    out = []
    for g in group:
        ref = usual(tabs, {g})
        for h, s, p, _ in J:
            if h == g:
                i, v, neg = T[s]
                # a set of 3 GSMs may share a series with another list entry; the checked series is left out as a whole
                r = screen(i, v, ref, alln[p]) if len(i) > 5 * WIN and len(ref) > 5 * WIN else dict(rows=len(i), kind="too few rows")
                out.append(dict(series=g, sample=s, platform=p, negative=neg, **r))
    return out


def init(j):
    full_speed()
    global JOBS
    JOBS = j


if __name__ == "__main__":
    if sys.argv[1] == "dev":
        dev()
    else:
        import rowfix_scan_get as G
        J = [j for j in G.jobs() if (D / f"{j[1]}.txt.gz").exists()]
        n, t0, todo = int(sys.argv[2]) if len(sys.argv) > 2 else 6, time.time(), []
        for f in sorted({FAMILY.get(j[2], j[2]) for j in J}):
            s = sorted({j[0] for j in J if FAMILY.get(j[2], j[2]) == f})
            k = min(n if f == "affy" else 2 if f == "illumina" else 1, len(s))
            todo += [(f, s[i::k]) for i in range(k)]
        with ProcessPoolExecutor(n, initializer=init, initargs=(J,)) as ex:
            res = [r for q in ex.map(job, todo) for r in q]
        res.sort(key=lambda r: (r["series"], r["sample"]))
        OUT.write_text(json.dumps(res, indent=0), encoding="utf8")
        print(len(res), "samples in", len({r["series"] for r in res}), "series,", round(time.time() - t0), "s")
