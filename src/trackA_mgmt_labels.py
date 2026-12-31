"""Track A MGMT: array-based MGMT promoter labels (MGMT-STP27) for TCGA-GBM and CPTAC GBM.

Labels only. Reads GDC methylation beta files, keeps only probes cg12434587 and cg12981137
(EPIC v2 aliases _BC11/_TC11), and applies the published MGMT-STP27 logistic model
(Bady 2012; coefficients read from the official mgmtstp27 package data, github badozor/mgmtstp27):
    logit p = 4.3215451 + 0.5271018*M(cg12434587) + 0.9264582*M(cg12981137),  M = log2(b/(1-b))
    methylated if p >= 0.3582476 (cutoff 1).
RNA files are listed by uuid only and never downloaded here.

    python src/trackA_mgmt_labels.py build   # writes output/trackA_mgmt_labels.json (refuses to overwrite)
"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import sys
import urllib.request

from trackA_tcga_manifest import post, digest, require

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/trackA_mgmt_labels.json"
GDC = "https://api.gdc.cancer.gov/"
COEF = (4.3215451, 0.5271018, 0.9264582)
CUT = 0.3582476
PROBES = {"cg12434587": "cg12434587", "cg12434587_BC11": "cg12434587",
          "cg12981137": "cg12981137", "cg12981137_TC11": "cg12981137"}
COHORTS = {"tcga_gbm": [{"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-GBM"}}],
           "cptac_gbm": [{"op": "=", "content": {"field": "cases.project.project_id", "value": "CPTAC-3"}},
                         {"op": "=", "content": {"field": "cases.disease_type", "value": "Gliomas"}}]}


def files(base, dt, wf=None):
    c = base + [{"op": "=", "content": {"field": "data_type", "value": dt}}]
    if wf:
        c.append({"op": "=", "content": {"field": "analysis.workflow_type", "value": wf}})
    hits = post("files", {"filters": {"op": "and", "content": c}, "size": 20000, "fields":
        "file_id,md5sum,access,platform,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type"})
    m = defaultdict(list)
    for h in hits:
        require(h["access"] == "open", "Controlled file")
        for cc in h["cases"]:
            for s in cc.get("samples") or []:
                if s.get("sample_type") == "Primary Tumor":
                    m[(cc["submitter_id"], s["submitter_id"])].append({"uuid": h["file_id"], "md5": h["md5sum"],
                                                                      "platform": h.get("platform")})
    return m


def probes(uuid):
    vals = {}
    for attempt in range(4):
        try:
            with urllib.request.urlopen(GDC + "data/" + uuid, timeout=300) as r:
                for line in r:
                    parts = line.decode().rstrip("\n").split("\t")
                    if parts[0] in PROBES and len(parts) > 1:
                        vals[PROBES[parts[0]]] = None if parts[1] in ("", "NA") else float(parts[1])
            return vals
        except OSError:
            if attempt == 3:
                raise


def stp27(v):
    if any(v.get(p) is None for p in ("cg12434587", "cg12981137")):
        return None
    m = {p: math.log2(b / (1 - b)) for p, b in v.items() if b is not None and 0 < b < 1}
    if len(m) < 2:
        return None
    z = COEF[0] + COEF[1] * m["cg12434587"] + COEF[2] * m["cg12981137"]
    return 1 / (1 + math.exp(-z))


def build():
    report = {"model": {"coef": COEF, "cut": CUT, "source": "github.com/badozor/mgmtstp27 data/MGMTSTP27.rda"},
              "rna_values_read": False, "cohorts": {}}
    for name, base in COHORTS.items():
        meth = files(base, "Methylation Beta Value")
        rna = files(base, "Gene Expression Quantification", "STAR - Counts")
        keys = sorted(k for k in meth if k in rna and len(meth[k]) == 1 and len(rna[k]) == 1)
        with ThreadPoolExecutor(8) as ex:
            vals = dict(zip(keys, ex.map(lambda k: probes(meth[k][0]["uuid"]), keys)))
        rows, flow = [], Counter(same_sample_single_file=len(keys))
        for k in keys:
            p = stp27(vals[k])
            if p is None:
                flow["excluded_probe_missing"] += 1; continue
            rows.append({"case": k[0], "case_sha256": digest(k[0]), "sample": k[1], "platform": meth[k][0]["platform"],
                         "meth_uuid": meth[k][0]["uuid"], "rna_uuid": rna[k][0]["uuid"],
                         "beta": vals[k], "stp27_p": round(p, 6), "label": int(p >= CUT)})
        flow["labelled_samples"] = len(rows)
        flow["patients"] = len({r["case"] for r in rows})
        flow["methylated_patients"] = len({r["case"] for r in rows if r["label"]})
        report["cohorts"][name] = {"flow": dict(flow), "rows": rows}
        print(name, dict(flow), Counter(r["platform"] for r in rows))
    return report


if __name__ == "__main__":
    if (sys.argv[1:] or [""])[0] != "build":
        raise SystemExit(__doc__)
    data = build()
    with OUT.open("x", encoding="utf-8") as f:
        json.dump(data, f, indent=1)
