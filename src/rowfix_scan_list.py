"""Lists public brain tumor expression tables (GEO) that rowfix can check: three samples per series, with row counts.
Reads descriptions only, no data tables.   py -3.14 src/rowfix_scan_list.py   -> output/rowfix_scan_list_2026-12-26.tsv"""
import json
import re
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "output/rowfix_scan_list_2026-12-26.tsv"
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
PLAT = ("GPL570", "GPL96", "GPL97", "GPL571", "GPL8300", "GPL6244", "GPL10558", "GPL6480", "GPL6947", "GPL6884")
WORDS = ("glioma", "gliomas", "glioblastoma", "astrocytoma", "oligodendroglioma", "GBM", '"brain tumor"', '"brain tumors"')
DONE = {"GSE108474", "GSE108476"} | {f"GSE{k}" for k in (5281, 50161, 100935, 134783, 36245, 117070, 137905, 9489, 112825, 19027, 49355, 37200, 164883, 112943, 7696, 87823, 131837)}


def get(url, tries=4):
    for t in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as h:
                return h.read().decode("utf8", "replace")
        except Exception:
            if t == tries - 1:
                raise
            time.sleep(2 * (t + 1))


def main():
    seen, jobs = set(), []
    for p in PLAT:
        term = f"({' OR '.join(w + '[Title]' for w in WORDS)}) AND {p}[ACCN] AND gse[ETYP] AND 8:2000[Number of Samples] AND \"Homo sapiens\"[Organism]"
        ids = json.loads(get(E + "esearch.fcgi?" + urllib.parse.urlencode(dict(db="gds", retmode="json", retmax=500, term=term))))["esearchresult"]["idlist"]
        time.sleep(.5)
        for a in range(0, len(ids), 100):
            r = json.loads(get(E + "esummary.fcgi?" + urllib.parse.urlencode(dict(db="gds", retmode="json", id=",".join(ids[a:a + 100])))))["result"]
            time.sleep(.5)
            for u in r["uids"]:
                d = r[u]
                if d["accession"] in DONE:
                    continue
                s = sorted(q["accession"] for q in d["samples"])
                jobs.append((p, d["accession"], d["title"], s))

    def look(j):
        p, g, title, s = j
        out = []
        for k in dict.fromkeys((0, len(s) // 2, len(s) - 1)):
            try:
                t = get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={s[k]}&targ=self&form=text&view=brief")
            except Exception as e:
                out.append((s[k], "?", f"error {type(e).__name__}"))
                continue
            pl, n = re.search(r"!Sample_platform_id = (\S+)", t), re.search(r"!Sample_data_row_count = (\d+)", t)
            out.append((s[k], pl[1] if pl else "?", n[1] if n else "?"))
        return out

    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(look, jobs))
    lines = ["series\tsample\tplatform\trows\tsamples_in_series\ttitle"]
    for (p, g, title, s), r in zip(jobs, res):
        for a, pl, n in r:
            if a not in seen:
                seen.add(a)
                lines.append(f"{g}\t{a}\t{pl}\t{n}\t{len(s)}\t{title}")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf8")
    print(len(jobs), "series found,", len(lines) - 1, "different samples ->", OUT)


if __name__ == "__main__":
    main()
