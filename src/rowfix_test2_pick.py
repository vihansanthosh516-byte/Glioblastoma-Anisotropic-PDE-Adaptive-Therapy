"""Picks fresh tables for the second locked test of rowfix, by chance (fixed seed), from the scan list. Reads file sizes only.
Only series whose scanned samples all fit their names, 12 to 150 samples, one chip type per file. py -3.14 src/rowfix_test2_pick.py"""
import json
import urllib.error
import urllib.request

import numpy as np

import rowfix_scan_get as G

ROOT, WANT = G.ROOT, {"GPL570": 3, "GPL96/GPL571": 3, "GPL10558": 3, "GPL6244": 4}  # GPL6244: the first one is the correct reference table


def size(u):
    try:
        with urllib.request.urlopen(urllib.request.Request(u, method="HEAD"), timeout=60) as h:
            return int(h.headers["Content-Length"])
    except urllib.error.HTTPError:
        return None


if __name__ == "__main__":
    n = {l.split("\t")[0]: int(l.split("\t")[4]) for l in (ROOT / "output/rowfix_scan_list_2026-12-26.tsv").read_text(encoding="utf8").splitlines()[1:]}
    S = {}
    for q in json.loads((ROOT / "output/rowfix_scan_2026-12-26.json").read_text()):
        S.setdefault(q["series"], []).append(q)
    rng, lines, total = np.random.default_rng(20261226), ["use\tseries\tplatform\tsamples\tbytes\turl"], 0
    for p, k in WANT.items():
        c = sorted(g for g, q in S.items() if {r["platform"] for r in q} <= set(p.split("/")) and all(r["kind"] == "fits" for r in q) and 12 <= n[g] <= 150)
        got = 0
        for g in rng.permutation(c):
            b = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz"
            s = size(b)
            if not s or s > 60e6 or s < 1e6:
                continue
            use = "reference" if p == "GPL6244" and got == 0 else "test"
            lines.append(f"{use}\t{g}\t{S[g][0]['platform']}\t{n[g]}\t{s}\t{b}")
            total, got = total + s, got + 1
            if got == k:
                break
        print(p, "candidates", len(c), "taken", got)
    for p in ("GPL570", "GPL96"):
        b = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{p[:-3] + 'nnn' if len(p) > 6 else 'GPLnnn'}/{p}/annot/{p}.annot.gz"
        s = size(b)
        lines.append(f"gene list\t-\t{p}\t-\t{s}\t{b}")
        total += s or 0
    (ROOT / "output/rowfix_test2_list_2026-12-26.tsv").write_text("\n".join(lines) + "\n", encoding="utf8")
    print("\n".join(l.rsplit("\t", 1)[0] for l in lines), "\ntotal MB", round(total / 1e6, 1))
