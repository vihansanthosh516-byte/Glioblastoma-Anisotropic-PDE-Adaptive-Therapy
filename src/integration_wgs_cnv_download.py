"""Download open GDC WGS copy-number segments (GATK4 CNV, primary tumour) for TCGA-GBM and TCGA-LGG.

Open-access files only; no token. Every file is checked against the GDC MD5 before it is written.
Writes data/external/gdc_wgs_cnv/seg/<file_id>.seg.txt and data/external/gdc_wgs_cnv/manifest.json (not in git).
Reruns fetch only files that are missing or damaged.
"""
import hashlib
import json
import re
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "external" / "gdc_wgs_cnv"
API = "https://api.gdc.cancer.gov"
BARCODE = re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]-\d{2}[A-Z]-[A-Z0-9]{4}-\d{2}")


def post(path, body):
    req = urllib.request.Request(API + path, json.dumps(body).encode(), {"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return r.read()


def listing():
    def eq(f, v):
        return {"op": "in", "content": {"field": f, "value": v}}
    flt = {"op": "and", "content": [
        eq("cases.project.project_id", ["TCGA-GBM", "TCGA-LGG"]), eq("analysis.workflow_type", ["GATK4 CNV"]),
        eq("access", ["open"]), eq("data_type", ["Copy Number Segment"]), eq("experimental_strategy", ["WGS"])]}
    r = json.loads(post("/files", {"filters": flt, "size": 5000, "fields":
                        "file_name,file_size,md5sum,access,cases.project.project_id,cases.submitter_id"}))
    assert r["data"]["pagination"]["total"] <= 5000
    rows = []
    for h in r["data"]["hits"]:
        m = BARCODE.search(h["file_name"])  # sample code 01 = primary solid tumour; blood (10) and recurrent (02) drop out
        if m:
            assert h["access"] == "open" and len(h["cases"]) == 1
            rows.append({"id": h["id"], "file_name": h["file_name"], "size": h["file_size"], "md5": h["md5sum"],
                         "project": h["cases"][0]["project"]["project_id"], "pid": h["cases"][0]["submitter_id"],
                         "aliquot": m.group(0), "sample": m.group(0)[:16]})
    return sorted(rows, key=lambda x: x["id"])


def good(row):
    p = OUT / "seg" / f"{row['id']}.seg.txt"
    return p.exists() and hashlib.md5(p.read_bytes()).hexdigest() == row["md5"]


def fetch(row):
    """One GET per file (the bulk endpoint returned HTTP 500 on 2026-12-21). Up to 4 tries."""
    for k in range(4):
        try:
            with urllib.request.urlopen(f"{API}/data/{row['id']}", timeout=60) as r:
                b = r.read()
            if hashlib.md5(b).hexdigest() == row["md5"]:
                (OUT / "seg" / f"{row['id']}.seg.txt").write_bytes(b)
                return
        except OSError as e:
            err = e
        time.sleep(2 ** k)
    print("failed", row["id"], locals().get("err", "checksum mismatch"))


if __name__ == "__main__":
    (OUT / "seg").mkdir(parents=True, exist_ok=True)
    rows = listing()
    todo = [r for r in rows if not good(r)]
    with ThreadPoolExecutor(8) as ex:
        list(ex.map(fetch, todo))
    bad = [r["id"] for r in rows if not good(r)]
    (OUT / "manifest.json").write_text(json.dumps({"source": API, "workflow": "GATK4 CNV", "files": rows, "bad": bad}, indent=1))
    for p in ("TCGA-GBM", "TCGA-LGG"):
        s = [r for r in rows if r["project"] == p]
        print(p, "files", len(s), "patients", len({r["pid"] for r in s}), "MB", round(sum(r["size"] for r in s) / 1e6, 1))
    print("listed", len(rows), "checksum ok", len(rows) - len(bad), "bad", len(bad))
