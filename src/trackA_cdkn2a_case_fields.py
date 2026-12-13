"""Post-run metadata coverage for A23-R. No expression, copy-number or variant files."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from trackA_a23_manifest import digest, require, retry
from trackA_glutamate_metadata import post


OUT = Path(__file__).resolve().parents[1] / "output"
URL = "https://api.gdc.cancer.gov/cases"
FIELDS = ("submitter_id,tissue_source_site.code,tissue_source_site.name,"
          "diagnoses.primary_diagnosis,follow_ups.molecular_tests.gene_symbol,"
          "follow_ups.molecular_tests.second_gene_symbol,follow_ups.molecular_tests.laboratory_test,"
          "follow_ups.molecular_tests.specialized_molecular_test,follow_ups.molecular_tests.test_result")


def coverage(files):
    query = {"filters": {"op": "in", "content": {"field": "files.file_id",
              "value": [item["rna"]["uuid"] for item in files]}}, "size": 1000, "fields": FIELDS}
    data = retry(post, URL, query)["data"]
    rows = data["hits"]
    require(len(rows) == data["pagination"]["total"] == len(files), "Roster length mismatch")
    require({digest(x["submitter_id"]) for x in rows} == {f["case_sha256"] for f in files},
            "Roster identity mismatch")
    diagnoses = Counter()
    site = molecular = explicit = 0
    for case in rows:
        tss = case.get("tissue_source_site") or {}
        if any(tss.get(k) and tss[k].lower() not in {"unknown", "not reported", "na", "--"}
               for k in ("name", "code")):
            site += 1
        descriptions = {d["primary_diagnosis"] for d in case.get("diagnoses", []) if d.get("primary_diagnosis")}
        diagnoses.update(descriptions)
        tests = [m for f in case.get("follow_ups", []) for m in f.get("molecular_tests", [])]
        molecular += int(bool(tests))
        if "IDH" in json.dumps([sorted(descriptions), tests]).upper():
            explicit += 1
    return {"case_matches": len(rows), "cases_with_site_code_or_name": site,
            "cases_with_molecular_test_records": molecular, "cases_with_explicit_idh_mention": explicit,
            "case_diagnosis_counts": dict(sorted(diagnoses.items()))}


if __name__ == "__main__":
    manifest = (OUT / "trackA_a23_manifest.json").read_bytes()
    lock = json.loads((OUT / "trackA_a23_release/lock.json").read_text())
    require(sha256(manifest).hexdigest() == lock["assay_manifest_sha256"], "Unlocked input")
    source = json.loads(manifest)
    info = {k: coverage(v["files"]) for k, v in source["cohorts"].items()}
    report = dict(source=URL, fields=FIELDS, manifest_sha256=lock["assay_manifest_sha256"], cohorts=info,
                  limits="Covers queried case records only. No imputation of wild type, no site inference from IDs.")
    print(info)
    (OUT / "trackA_a23_case_fields.json").write_text(json.dumps(report, indent=2) + "\n")
