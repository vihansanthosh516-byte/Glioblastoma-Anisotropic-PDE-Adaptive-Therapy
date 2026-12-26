"""REMBRANDT (GEO GSE108474 RNA, GSE108475 SNP): CDKN2A array RNA, chr9 copy number around CDKN2A, age range, diagnosis, grade.
SURVIVAL IS NOT READ HERE: the two survival columns are dropped, only "filled in or not" is kept.
Modes: cn | rna | clin. Writes data/external/integration_rembrandt/{cn,rna,clin}.json. Positions are those in the files (CDKN2A at about 21.96 to 21.98 Mb on chr9, hg17/hg18)."""
import csv
import gzip
import json
import re
import struct
import sys
import tarfile
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parent.parent / "data" / "external" / "integration_rembrandt"
COLS = [("chr", "u1"), ("pos", ">u4"), ("l2r", ">f4"), ("hmm", ">f4"), ("state", "u1"), ("rest", "V31")]  # 45 bytes after the probe name, whose width differs between files


def rows(b):
    """the CopyNumber table of one Affymetrix CN4.cnchp file"""
    p = struct.unpack_from(">I", b, 6)[0]  # first data group
    first = struct.unpack_from(">I", b, p + 4)[0]
    start = struct.unpack_from(">I", b, first)[0]
    n = struct.unpack_from(">i", b, first + 8)[0]
    p = first + 12 + 2 * n
    params, p = struct.unpack_from(">i", b, p)[0], p + 4
    for _ in range(params):
        for size in (2, 1, 2):
            p += 4 + size * struct.unpack_from(">i", b, p)[0]
    nc, p, w = struct.unpack_from(">I", b, p)[0], p + 4, 0
    for _ in range(nc):
        p += 4 + 2 * struct.unpack_from(">i", b, p)[0]
        w += struct.unpack_from(">i", b, p + 1)[0]
        p += 5
    n = struct.unpack_from(">I", b, p)[0]
    return np.frombuffer(b, np.dtype([("name", f"V{w - 45}")] + COLS), n, start)


def cn(limit=None):
    out, tar = {}, tarfile.open(D / "GSE108475_RAW.tar", "r|")
    try:
        for m in tar:
            if "cnchp" not in m.name.lower() or "_B_" in m.name:
                continue
            a = rows(gzip.decompress(tar.extractfile(m).read()))
            auto = a[(a["chr"] >= 1) & (a["chr"] <= 22)]
            q = a[(a["chr"] == 9) & (a["pos"] > 20_500_000) & (a["pos"] < 23_500_000)]
            out[m.name] = {"probes": len(a), "median": float(np.nanmedian(auto["l2r"])), "noise": float(np.nanmedian(np.abs(np.diff(auto["l2r"])))),
                           "share_state2": float((auto["state"] == 2).mean()), "cdkn2a": [[int(r["pos"]), round(float(r["l2r"]), 4), round(float(r["hmm"]), 4), int(r["state"])] for r in q]}
            if limit and len(out) >= limit:
                break
    except tarfile.ReadError as e:
        print("archive ended early:", e)
    return out


def main():
    if sys.argv[1] in ("cn", "try"):
        out = cn(int(sys.argv[2]) if len(sys.argv) > 2 else None)
        print("files", len(out))
        if sys.argv[1] == "cn":
            (D / "cn.json").write_text(json.dumps(out))
        for k, v in list(out.items())[:6]:
            print(k, {q: v[q] for q in v if q != "cdkn2a"}, [r for r in v["cdkn2a"] if 21_700_000 < r[0] < 22_200_000])
    if sys.argv[1] == "rna":
        want, out = ("207039_at", "209644_x_at", "211156_at"), {}
        with gzip.open(D / "GSE108474_REMBRANDT_GeneExpression.txt.gz", "rt") as f:
            out["columns"] = f.readline().rstrip("\r\n").split("\t")
            for line in f:
                k = line[:40].split("\t")[0].strip('"')
                if k in want or re.fullmatch(r"CDKN2A", k):
                    out[k] = line.rstrip("\r\n").split("\t")[1:]
        print(len(out["columns"]), out["columns"][:4], {k: (len(v), v[:4]) for k, v in out.items() if k != "columns"})
        (D / "rna.json").write_text(json.dumps(out))
    if sys.argv[1] == "clin":
        r = list(csv.DictReader(gzip.open(D / "GSE108474_REMBRANDT_clinical.data.txt.gz", "rt", encoding="latin1"), delimiter="\t"))
        out = {q["SUBJECT_ID"]: {"has_os": all(q[k].strip() not in ("", "NA", "--", "null", "NULL") for k in ("EVENT_OS", "OVERALL_SURVIVAL_MONTHS")),
                                 **{k: q[k].strip() for k in ("AGE_RANGE", "DISEASE_TYPE", "WHO_GRADE", "INSTITUTION_NAME", "GENDER")}} for q in r}
        (D / "clin.json").write_text(json.dumps(out))
        print(len(out), "patients; survival values not stored")


if __name__ == "__main__":
    main()
