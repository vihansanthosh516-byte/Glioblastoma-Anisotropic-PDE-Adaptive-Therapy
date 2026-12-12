"""Track B QC: fetch UPENN-GBM NIfTI (HF mirror MedOtter/UPENN-GBM, CC BY 4.0).

Downloads, for the 147 scans with an expert-corrected mask:
  automated mask + 4 structural images (all 147),
  expert-corrected mask: DEV ONLY unless --test is given (test truth stays unread until lock).
Run: .venv/Scripts/python.exe -W ignore src/trackB_qc_fetch.py [--test]
"""
from __future__ import annotations

import json
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEST = PROJECT_ROOT / "data" / "external" / "upenn_hf"
SPLIT = PROJECT_ROOT / "output" / "trackB_qc" / "split.json"
BASE = "https://huggingface.co/datasets/MedOtter/UPENN-GBM/resolve/main/"
MODS = ("FLAIR", "T1", "T1GD", "T2")


def get(rel: str) -> str:
    out = DEST / rel
    if out.exists() and out.stat().st_size > 0:
        return "skip"
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part")
    urllib.request.urlretrieve(BASE + rel, tmp)
    tmp.replace(out)
    return "ok"


def main():
    want_test = "--test" in sys.argv
    split = json.loads(SPLIT.read_text())["split"]
    jobs = []
    for pid, s in split.items():
        sid = f"{pid}_11"
        jobs.append(f"automated_segm/{sid}_automated_approx_segm.nii.gz")
        jobs += [f"images_structural/{sid}/{sid}_{m}.nii.gz" for m in MODS]
        if s == "dev" or want_test:
            jobs.append(f"images_segm/{sid}_segm.nii.gz")
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(get, jobs))
    print(len(jobs), "files;", res.count("ok"), "downloaded;", res.count("skip"), "present")


if __name__ == "__main__":
    main()
