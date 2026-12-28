"""Fresh tables for the third locked test of rowfix (against MuFu and CADE). Rules: paper/rowfix_test3_rules_DRAFT_2026-12-28.md
pick: puts all unused series of the scan list in a random order (fixed seed). Needs no network.   py -3.14 src/rowfix_test3_pick.py pick
get:  downloads in that order from GEO until every chip family has 5 tables that pass the entry check. The first is the correct table, the other 4 are the test.
Entry check, before any repair method runs: file of 1 to 60 MB, at least 5,000 rows, no shared samples, and the names fit the usual level of the other tables of the family (screen() of rowfix_scan)."""
import gzip
import sys
import urllib.request

import numpy as np

import rowfix_bench as B
import rowfix_bench2 as B2
import rowfix_scan as S

import rowfix as W

ROOT = B.ROOT
D = ROOT / "data/external/rowfix_test3"
ORDER, LIST = ROOT / "output/rowfix_test3_order_2026-12-28.tsv", ROOT / "output/rowfix_test3_tables_2026-12-28.tsv"
FAMILIES, EACH, SEED = {"GPL570": ("GPL570",), "GPL96": ("GPL96", "GPL571"), "GPL10558": ("GPL10558",), "GPL6244": ("GPL6244",)}, 5, 20261228
GENES = ("GPL570", "GPL96", "GPL10558", "GPL6244")


def used():
    t2 = [l.split("\t")[1] for l in (ROOT / "output/rowfix_test2_list_2026-12-26.tsv").read_text(encoding="utf8").splitlines()[1:]]
    return set(B.PRACTICE) | set(B.TEST) | set(B2.REF.values()) | set(t2)


def pick():
    P, n = {}, {}
    for l in (ROOT / "output/rowfix_scan_list_2026-12-26.tsv").read_text(encoding="utf8").splitlines()[1:]:
        q = l.split("\t")
        P.setdefault(q[0], set()).add(q[2])
        n[q[0]] = int(q[4])
    rng, out = np.random.default_rng(SEED), ["family\torder\tseries\tplatform\tsamples"]
    for f, ok in FAMILIES.items():
        c = sorted(g for g in P if P[g] <= set(ok) and len(P[g]) == 1 and 12 <= n[g] <= 150 and g not in used())
        out += [f"{f}\t{i + 1}\t{g}\t{next(iter(P[g]))}\t{n[g]}" for i, g in enumerate(rng.permutation(c))]
        print(f, len(c), "candidates")
    ORDER.write_text("\n".join(out) + "\n", encoding="utf8")


def url(g):
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz"


def fetch(u, f):
    if f.exists():
        return True
    try:
        with urllib.request.urlopen(u, timeout=120) as h:
            if not 1e6 <= int(h.headers["Content-Length"]) <= 60e6:
                return False
            b = h.read()
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return False
        raise
    f.with_suffix(".part").write_bytes(b)
    f.with_suffix(".part").rename(f)
    return True


def samples(g):
    with gzip.open(D / f"{g}_series_matrix.txt.gz", "rt", encoding="utf8", errors="replace") as h:
        return set(next(l for l in h if l.startswith("!Sample_geo_accession")).rstrip().replace('"', "").split("\t")[1:])


def get():
    import rowfix_bench3 as B3
    D.mkdir(parents=True, exist_ok=True)
    for p in GENES:
        u = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{p[:-3] + 'nnn' if len(p) > 6 else 'GPLnnn'}/{p}/annot/{p}.annot.gz"
        assert fetch(u, D / f"{p}.annot.gz"), p
    J, lines, total = [l.split("\t") for l in ORDER.read_text(encoding="utf8").splitlines()[1:]], ["use\tseries\tplatform\tsamples\tbytes"], 0
    for f in FAMILIES:
        todo, have, lev = [(q[2], q[3]) for q in J if q[0] == f], [], {}
        while True:
            while len(have) < EACH:
                if not todo:
                    sys.exit(f"{f}: not enough tables")
                g, p = todo.pop(0)
                if not fetch(url(g), D / f"{g}_series_matrix.txt.gz") or any(samples(g) & samples(k) for k, _ in have):
                    continue
                n, V = B3.load(g)
                if len(n) < 5000 or len(set(n)) < len(n) or V.shape[1] < 12:
                    continue
                lev[g] = dict(zip(n, W.nscore(W.clean(V).mean(1)).tolist()))
                have.append((g, p))
            tabs = list(lev.items())
            fit = {g: S.screen(list(lev[g]), np.array(list(lev[g].values())), S.usual(tabs, {g}), sorted(set().union(*lev.values()))) for g, _ in have}
            bad = [g for g, r in fit.items() if r["kind"] != "fits"]
            if not bad:
                break
            w = min(bad, key=lambda g: fit[g].get("fit", -1))  # one wrong table can spoil the others: take out the worst, then look again
            have = [q for q in have if q[0] != w]
            del lev[w]
            print(f, "one table did not pass the entry check", flush=True)  # not named: see the scan rules
        for i, (g, p) in enumerate(have):
            s = (D / f"{g}_series_matrix.txt.gz").stat().st_size
            total += s
            lines.append(f"{'test' if i else 'reference'}\t{g}\t{p}\t{B3.load(g)[1].shape[1]}\t{s}")
    LIST.write_text("\n".join(lines) + "\n", encoding="utf8")
    print("\n".join(lines), "\nMB", round(total / 1e6, 1))


if __name__ == "__main__":
    {"pick": pick, "get": get}[sys.argv[1]]()
