"""Draws new tables for rowfix, from ALL public GEO series of two chips, not only brain tumors. No repair method is run here.
The series numbers come from the head of the family file of each chip on the GEO server. Random order (seed 8). Series that an earlier rowfix scan or test has seen are left out.
Roles by the order drawn: library (correct tables), practice (may be looked at), test (locked).
py -3.14 src/rowfix_test8_tables.py"""
import re
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor

import rowfix_test7 as R  # first: it also limits the math threads

import numpy as np

import rowfix as W

T = R.T
D8 = T.ROOT / "data/external/rowfix_test8"
LIST = T.ROOT / "output/rowfix_test8_tables_2026-12-31.tsv"
ROLES = (("library", 15), ("practice", 8), ("test", 14))
CHIPS = ("GPL570", "GPL10558")


def series(p):
    f = D8 / f"{p}.series"
    if not f.exists():
        u = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{p[:-3] + 'nnn' if len(p) > 6 else 'GPLnnn'}/{p}/soft/{p}_family.soft.gz"
        with urllib.request.urlopen(urllib.request.Request(u, headers={"Range": "bytes=0-3000000"}), timeout=120) as h:
            t = zlib.decompressobj(31).decompress(h.read()).decode("utf8", "replace")
        f.write_text("\n".join(re.findall(r"^!Platform_series_id = (GSE\d+)", t, re.M)) + "\n")
    return f.read_text().split()


def main():
    D8.mkdir(parents=True, exist_ok=True)
    seen = {g for f in (T.ROOT / "output").glob("rowfix_*.tsv") if f != LIST for g in re.findall(r"GSE\d+", f.read_text(encoding="utf8"))}
    for p in CHIPS:
        T.P3.fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{p[:-3] + 'nnn' if len(p) > 6 else 'GPLnnn'}/{p}/annot/{p}.annot.gz", D8 / f"{p}.annot.gz")
    lines, want = ["use\tseries\tplatform\tsamples\tbytes"], sum(n for _, n in ROLES) + 8
    who, ids, study = set(), set(), set()
    for d, g in R.used() + [(R.D7, l.split("\t")[1]) for l in R.LIST.read_text().splitlines()[1:]]:
        ids |= R.samples(d, g)
        study |= R.S.study(d, g)[0]
    for p in CHIPS:
        L, why, have, z = series(p), dict(seen=0, file=0, shared_or_same_study=0, same_contact=0, size=0, entry=0, near_copies=0), [], {}
        L = [L[i] for i in np.random.default_rng(8).permutation(len(L))]
        a = 0
        while len(have) < want:
            part = [g for g in L[a:a + 16]]
            a += 16
            why["seen"] += sum(g in seen for g in part)
            part = [g for g in part if g not in seen]

            def get(g):
                try:
                    return T.P3.fetch(T.P3.url(g), D8 / f"{g}_series_matrix.txt.gz")
                except OSError:
                    return False
            with ThreadPoolExecutor(6) as ex:
                got = list(ex.map(get, part))
            for g, k in zip(part, got):
                if not k:
                    why["file"] += 1  # also series with more than one chip, and files under 1 or over 60 MB
                    continue
                i, (s, c) = R.samples(D8, g), R.S.study(D8, g)
                if i & ids or s & study:
                    why["shared_or_same_study"] += 1
                    continue
                if c in who:
                    why["same_contact"] += 1
                    continue
                if not 12 <= len(i) <= 150:
                    why["size"] += 1
                    continue
                try:
                    n, X = R.load(D8, g)
                except (ValueError, IndexError):
                    why["size"] += 1
                    continue
                if len(n) < 20000 or len(set(n)) < len(n) or X.shape[1] < 12:
                    why["size"] += 1
                    continue
                ids |= i
                study |= s
                who.add(c)
                z[g] = dict(zip(n, W.nscore(X.mean(1)).tolist()))
                have.append(g)
                if len(have) == want:
                    break
        print(p, "looked at", a, "series", why, flush=True)
        names = sorted(set().union(*z.values()))
        while True:  # entry check as before: the worst is taken out until all fit
            fit = {g: T.S.screen(list(z[g]), np.array(list(z[g].values())), T.S.usual(list(z.items()), {g}), names) for g in have}
            bad = [g for g in have if fit[g]["kind"] != "fits"]
            if not bad:
                break
            w = min(bad, key=lambda g: fit[g].get("fit", -1))
            have.remove(w)
            del z[w]
            why["entry"] += 1
        both = np.random.default_rng(8).permutation(sorted(set.intersection(*[set(v) for v in z.values()])))[:4000]
        U = {}
        for g in have:
            n, X = R.load(D8, g)
            at = {q: i for i, q in enumerate(n)}
            X = X[[at[q] for q in both]].astype("f8")
            X -= X.mean(1, keepdims=True)
            X -= X.mean(0)
            U[g] = X / np.maximum(np.linalg.norm(X, axis=0), 1e-9)
        for g in list(have):  # gene-centred: samples that are also in another series
            if any(float((U[g].T @ U[h]).max()) > .9 for h in have if h != g):
                have.remove(g)
                why["near_copies"] += 1
        print(p, "left", len(have), "| left out:", why, flush=True)  # tables that do not pass are not named: see the scan rules
        i = 0
        for role, k in ROLES:
            for g in have[i:i + k]:
                lines.append(f"{role}\t{g}\t{p}\t{R.load(D8, g)[1].shape[1]}\t{(D8 / f'{g}_series_matrix.txt.gz').stat().st_size}")
            i += k
        LIST.write_text("\n".join(lines) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
