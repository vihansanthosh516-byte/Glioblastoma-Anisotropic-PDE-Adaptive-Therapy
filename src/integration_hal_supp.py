"""Agreement counts from Table S1 of the 2025 JNEN CDKN2A study (doi 10.1093/jnen/nlaf062). Writes counts only, no patient rows."""
import json
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

from scipy.stats import beta

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "data" / "external" / "hal_jnen_2025_supp" / "Table S1 revised.xlsx"
OUT = ROOT / "output" / "integration_hal_supp_2026-12-22.json"
N = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
COLS = {"B": "fish", "C": "ngs_log2_-1", "D": "ngs_log2_-0.4", "E": "array", "G": "reference", "H": "p16", "I": "mtap"}


def rows():
    z = zipfile.ZipFile(SRC)
    ss = ["".join(t.text or "" for t in s.iter(N + "t")) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
    for r in list(ET.fromstring(z.read("xl/worksheets/sheet1.xml")).iter(N + "row"))[1:41]:
        d = {}
        for c in r:
            k, v = re.sub(r"\d", "", c.get("r")), c.find(N + "v")
            if k in COLS and v is not None:
                word = ss[int(v.text)].split()[0]
                d[COLS[k]] = {"POSITIVE": 1, "NEGATIVE": 0, "FAILED": None}[word]
        assert set(d) == set(COLS.values())
        yield d


def share(k, n):
    lo = float(beta.ppf(0.025, k, n - k + 1)) if k else 0.0
    hi = float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0
    return {"k": k, "n": n, "share": k / n, "ci95": [lo, hi]}


R = list(rows())
assert len(R) == 40
res = {"n": 40, "positive": {c: sum(r[c] == 1 for r in R) for c in COLS.values()},
       "failed": {c: sum(r[c] is None for r in R) for c in COLS.values()}, "array_vs": {}}
for c in COLS.values():
    if c != "array":
        p, q = [r for r in R if r[c] == 1], [r for r in R if r[c] == 0]
        res["array_vs"][c] = {"array_positive_when_positive": share(sum(r["array"] for r in p), len(p)),
                              "array_negative_when_negative": share(sum(1 - r["array"] for r in q), len(q))}
three = [r for r in R if r["fish"] is not None]
res["reference_equals_2_of_3_vote"] = [sum((r["fish"] + r["ngs_log2_-1"] + r["array"] >= 2) == bool(r["reference"]) for r in three), len(three)]
res["fish_ngs_array_all_agree"] = [sum(r["fish"] == r["ngs_log2_-1"] == r["array"] for r in three), len(three)]
OUT.write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
