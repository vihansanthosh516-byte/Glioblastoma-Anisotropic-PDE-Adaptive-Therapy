"""Downloads the sample tables listed in output/rowfix_scan_list_2026-12-26.tsv from GEO (user approved 2026-12-26).
py -3.14 src/rowfix_scan_get.py   -> data/external/rowfix_scan/<sample>.txt.gz (safe to run again: finished files are kept)"""
import gzip
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "data/external/rowfix_scan"
PLAT = {"GPL570", "GPL96", "GPL97", "GPL571", "GPL10558", "GPL6244", "GPL6480", "GPL6947", "GPL6884", "GPL8300"}


def jobs():
    q = [l.split("\t") for l in (ROOT / "output/rowfix_scan_list_2026-12-26.tsv").read_text(encoding="utf8").splitlines()[1:]]
    return [(g, s, p, int(n)) for g, s, p, n, *_ in q if p in PLAT and n.isdigit() and int(n) > 5000]


def one(j):
    g, s, p, n = j
    f = D / f"{s}.txt.gz"
    if f.exists():
        return 0, None
    why = ""
    for t in range(4):
        try:
            with urllib.request.urlopen(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={s}&targ=self&form=text&view=data", timeout=120) as h:
                b = h.read()
            a = b.find(b"!sample_table_begin")
            z = b.find(b"!sample_table_end")
            rows = b[a:z].count(b"\n") - 2
            if a >= 0 and z > a and rows == n:
                q = f.with_suffix(".part")
                q.write_bytes(gzip.compress(b, 4))
                q.replace(f)
                return len(b), None
            why = f"{rows} rows, expected {n}"
        except Exception as e:
            why = f"{type(e).__name__} {e}"
        time.sleep(3 * (t + 1))
    return 0, f"{s} {why}"


if __name__ == "__main__":
    D.mkdir(parents=True, exist_ok=True)
    J, t0, size, bad = jobs(), time.time(), 0, []
    with ThreadPoolExecutor(4) as ex:
        for i, (b, e) in enumerate(ex.map(one, J), 1):
            size += b
            if e:
                bad.append(e)
            if i % 50 == 0:
                print(i, "of", len(J), round(size / 1e6), "MB", round(time.time() - t0), "s", flush=True)
    print("done", len(J) - len(bad), "of", len(J), round(size / 1e6), "MB; failed:", bad)
