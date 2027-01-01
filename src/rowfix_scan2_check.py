"""Outside check of the leads of the second scan (rowfix_scan2.py). The published values are compared with the lab's own raw table (non-normalized file on the GEO server),
once under the published names and once under the names that rowfix gives. rowfix never sees the raw table.
python3 src/rowfix_scan2_check.py <series> <chip> [raw file name]      the series numbers are not written here because the owners do not know yet
Result stays local: data/external/rowfix_scan2/check/"""
import json
import re
import sys
import time
import urllib.error
import urllib.request

import rowfix_scan2 as Q  # first: it also limits the math threads

import numpy as np

import rowfix as W
from rowfix_speed import full_speed

C = Q.D / "check"


def folder(g):
    return f"{Q.BASE}/series/{g[:-3]}nnn/{g}/suppl/"


def raw_files(g):
    try:
        with urllib.request.urlopen(folder(g), timeout=60) as h:
            return [f for f in re.findall(r'<a href="([^/?"][^"]*)">', h.read().decode()) if not f.startswith("http")]
    except urllib.error.HTTPError:
        return []


def addresses(p):
    """bead number -> probe name of an Illumina chip, from the platform table that the GEO server keeps"""
    f = C / f"{p}.address.json"
    if not f.exists():
        out, c = {}, None
        u = f"{Q.BASE}/platforms/{p[:-3]}nnn/{p}/soft/{p}_family.soft.gz"
        for l in Q.lines(u, 1e8):
            if l.startswith(b"!platform_table_begin"):
                c = -1
            elif l.startswith(b"!platform_table_end"):
                break
            elif c is not None:
                q = l.decode("utf8", "replace").split("\t")
                if c == -1:
                    c = q.index("Array_Address_Id")
                elif len(q) > c and q[c].strip().isdigit():
                    out[str(int(q[c]))] = q[0]
        f.write_text(json.dumps(out))
    return json.loads(f.read_text())


def raw_table(g, f, p=""):
    """names and the signal columns of a raw table: every column that is mostly numbers and is not a p-value"""
    T = [re.split("\t|;|,(?=\")" if "csv" not in f else ",", l.decode("utf8", "replace").rstrip("\r\n")) for l in Q.lines(folder(g) + f, 3e8)]
    at = max(range(min(60, len(T))), key=lambda i: sum(q.strip('"') != "" for q in T[i]) if re.search("ID_REF|PROBE_ID|ProbeID|ILMN|Probe", " ".join(T[i])[:3000], re.I) and not re.search(r"ILMN_\d", " ".join(T[i])) else 0)
    head, body = [q.strip('" ') for q in T[at]], [q for q in T[at + 1:] if len(q) > 2]
    name = lambda q: q.strip('" ')
    k = next((j for j in range(min(12, len(head))) if sum(bool(re.match(r'"?(ILMN_\d+|\d+(_[a-z])*_at)"?$', q[j])) for q in body[:200] if len(q) > j) > 100), None)
    if k is None:  # the file has bead numbers
        a = addresses(p)
        k = next(j for j in range(min(12, len(head))) if sum(name(q[j]) in a for q in body[:200] if len(q) > j) > 100)
        name = lambda q: a.get(q.strip('" '), q)
    V = np.array([[Q.number(q[j].strip('"')) if len(q) > j else np.nan for j in range(len(head))] for q in body])
    use = [j for j in range(len(head)) if j != k and np.isfinite(V[:, j]).mean() > .5 and np.nanmax(V[:, j]) > 1.5 and len(np.unique(V[:, j])) > 2000]
    return [name(q[k]) for q in body], V[:, use], [head[j] for j in use]


def helpers(p, leave, n=8):
    """correct tables of the same chip from random series (names must fit the usual levels)"""
    f, out, seen = C / f"{p}.pool.npz", [], set()
    if not f.exists():
        r = Q.usual(p)
        for g in Q.series(p):
            m, j, _ = None, None, None
            u = f"{Q.BASE}/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz"
            ids, V = [], []
            try:
                on = False
                for l in Q.lines(u, 2e7):
                    if l.startswith(b"!series_matrix_table_end"):
                        on = False
                    elif on:
                        q = l.decode("utf8", "replace").replace('"', "").split("\t")
                        ids.append(q[0])
                        V.append([Q.number(v) for v in q[1:]])
                    on |= l.startswith(b'"ID_REF"')
                V = np.array(V, "f4")
            except (OSError, ValueError):
                continue
            if V.ndim < 2 or not 12 <= V.shape[1] <= 80 or len(ids) < .8 * len(r) or len(set(ids)) < len(ids):
                continue
            ok = np.isfinite(V).mean(1) > .5
            ids, V = np.array(ids)[ok], V[ok]
            k = [i for i, q in enumerate(ids) if q in r]
            x = W.nscore(np.nanmedian(V[k], 1))
            if len(k) < .6 * len(r) or (V < 0).mean() > .2 or np.corrcoef(x, [r[q] for q in ids[k]])[0, 1] < .7:
                continue
            out += [ids, W.clean(V)]
            seen.add(g)
            if len(out) == 2 * n:
                break
        C.mkdir(exist_ok=True)
        np.savez_compressed(f, *out, who=np.array(sorted(seen)))
    z = np.load(f)
    assert leave not in z["who"]
    return [(z[f"arr_{i}"].tolist(), z[f"arr_{i + 1}"]) for i in range(0, 2 * n, 2)]


def corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float((W.Z(W.nscore(a[ok])) * W.Z(W.nscore(b[ok]))).mean()) if ok.sum() > 100 else float("nan")


def check(g, p, f=None):
    t0 = time.time()
    S = Q.family(g, p, 40)
    names = S[0][1]
    S = [s for s in S if s[1] == names]
    X = W.clean(np.array([s[2] for s in S], "f4").T)
    out = dict(series=g, chip=p, samples=len(S), rows=len(names))
    r = W.repair_many(X, names, helpers(p, g))
    new = r["name"]
    out.update(named=float(np.mean([a is not None for a in new])), changed=float(np.mean([a is not None and a != b for a, b in zip(new, names)])))
    have = raw_files(g)
    out["files"] = have
    for q in [f] if f else [q for q in have if re.search("non.?norm|raw", q, re.I) and re.search(r"\.(txt|csv|tsv)", q)]:
        try:
            i, V, cols = raw_table(g, q, p)
        except (StopIteration, ValueError, OSError) as e:
            out[q] = "not read: " + type(e).__name__
            continue
        at = {k: j for j, k in enumerate(i)}
        u = Q.usual(p)
        b = [k for k in i if k in u]
        res = dict(raw_rows=len(i), columns=len(cols), raw_fits_usual_levels=corr(V[[at[k] for k in b], 0], np.array([u[k] for k in b])))
        a, c = [j for j, k in enumerate(names) if k in at], [j for j, k in enumerate(new) if k in at]
        d = [j for j in c if new[j] != names[j]]
        for what, rows, nm in (("published names", a, names), ("rowfix names", c, new), ("rowfix names, changed rows only", d, new), ("published names, changed rows only", [j for j in d if names[j] in at], names)):
            M = [[corr(X[rows, s], V[[at[nm[j]] for j in rows], k]) for k in range(len(cols))] for s in range(min(3, X.shape[1]))] if len(rows) > 100 else [[float("nan")]]
            res[what] = dict(rows=len(rows), best_match_per_sample=[round(float(np.max(m)), 4) for m in M])
        out[q] = res
    out["seconds"] = round(time.time() - t0)
    C.mkdir(exist_ok=True)
    (C / f"{g}.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(C / f"{g}_names.npz", published=np.array(names), rowfix=np.array([a or "" for a in new]))
    return out


if __name__ == "__main__":
    full_speed()
    print(json.dumps(check(*sys.argv[1:]), indent=1))
