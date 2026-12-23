"""Real new labs for the RNA-label correction: GLASS (without TCGA patients) and CPTAC GBM. From cBioPortal: CDKN2A RNA, CDKN2A DNA call,
age, grade, IDH. NO survival field is requested. Retries, because the site was down on 2026-12-22."""
import json
import time
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "data" / "external" / "integration_rna_newlab.json"
API = "https://www.cbioportal.org/api/"
BLOCK = ("OS", "SURV", "VITAL", "DEATH", "PFS", "DFS", "DSS", "STATUS_OS", "FOLLOW")


def call(path, body=None):
    for k in range(360):
        try:
            r = urllib.request.Request(API + path, json.dumps(body).encode() if body else None, {"Content-Type": "application/json", "Accept": "application/json"})
            return json.load(urllib.request.urlopen(r, timeout=60))
        except Exception as e:
            err = e
            time.sleep(120)
    raise err


def main():
    out = {}
    for s, cn, rn in (("difg_glass", "cna", "rna_seq_mrna"), ("gbm_cptac_2021", "gistic", "mrna")):
        attrs = call(f"studies/{s}/clinical-attributes?pageSize=1000")
        want = [a for a in attrs if any(w in a["clinicalAttributeId"] for w in ("AGE", "GRADE", "IDH")) and not any(b in a["clinicalAttributeId"] for b in BLOCK)]
        x = {p: call(f"molecular-profiles/{s}_{p}/molecular-data/fetch", {"entrezGeneIds": [1029], "sampleListId": s + "_all"}) for p in (cn, rn)}
        out[s] = {"profiles": [(p["molecularProfileId"], p["datatype"], p["name"], p.get("description")) for p in call(f"studies/{s}/molecular-profiles")],
                  "cna": {r["sampleId"]: (r["patientId"], r["value"]) for r in x[cn]}, "rna": {r["sampleId"]: (r["patientId"], r["value"]) for r in x[rn]},
                  "clin": {a["clinicalAttributeId"]: {(r["patientId"] if a["patientAttribute"] else r["sampleId"]): r["value"] for r in
                           call(f"studies/{s}/clinical-data?clinicalDataType={'PATIENT' if a['patientAttribute'] else 'SAMPLE'}&attributeId={a['clinicalAttributeId']}&pageSize=100000")} for a in want}}
        print(s, "cna", len(x[cn]), "rna", len(x[rn]), {k: len(v) for k, v in out[s]["clin"].items()}, flush=True)
    OUT.write_text(json.dumps(out))
    print("saved", OUT.stat().st_size)


if __name__ == "__main__":
    main()
