"""Fresh patients for the patient-choice test: TCGA GBM patients with ARRAY RNA that are NOT among the 504 RNA-seq patients used so far. cBioPortal API.
CDKN2A array RNA, copy call, age, IDH. No survival field is requested. Prints counts only, never how RNA and DNA go together."""
import json

import integration_rna_newlab_fetch as F

F.OUT = F.OUT.with_name("integration_rna_array.json")
S = "gbm_tcga"
pr = [(p["molecularProfileId"], p["molecularAlterationType"], p["datatype"], p["name"]) for p in F.call(f"studies/{S}/molecular-profiles")]
print(*[p for p in pr if p[1] in ("MRNA_EXPRESSION", "COPY_NUMBER_ALTERATION")], sep="\n")
out = {"profiles": pr, "x": {}}
for p, kind, dt, _ in pr:
    if (kind == "MRNA_EXPRESSION" and dt == "CONTINUOUS") or (kind == "COPY_NUMBER_ALTERATION" and dt == "DISCRETE"):
        r = F.call(f"molecular-profiles/{p}/molecular-data/fetch", {"entrezGeneIds": [1029], "sampleListId": S + "_all"})
        out["x"][p] = {q["sampleId"]: q["value"] for q in r}
        print(p, len(r))
for s, words in ((S, ("AGE",)), ("lgggbm_tcga_pub", ("IDH", "AGE", "GRADE"))):
    A = [a for a in F.call(f"studies/{s}/clinical-attributes?pageSize=1000") if any(w in a["clinicalAttributeId"] for w in words) and not any(b in a["clinicalAttributeId"] for b in F.BLOCK)]
    for a in A:
        r = F.call(f"studies/{s}/clinical-data?clinicalDataType={'PATIENT' if a['patientAttribute'] else 'SAMPLE'}&attributeId={a['clinicalAttributeId']}&pageSize=100000")
        out[f"{s}:{a['clinicalAttributeId']}"] = {q["patientId"]: q["value"] for q in r}
        print(s, a["clinicalAttributeId"], len(r), sorted({q["value"] for q in r})[:4])
F.OUT.write_text(json.dumps(out))
