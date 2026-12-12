"""Outcome-blind inventory for the paired CPTAC CDKN2A assay question."""

import hashlib
import json
from pathlib import Path

from trackA_glutamate_metadata import GDC, post, sample_metadata

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output" / "trackA_cdkn2a_metadata_2026-12-11.json"
STUDIES = {"discovery": "PDC000204", "confirmatory": "PDC000446"}
ASSAYS = {
    "rna": ("Gene Expression Quantification", "STAR - Counts"),
    "dna": ("Gene Level Copy Number", "AscatNGS"),
}


def linked_files(cases, assay):
    data_type, workflow = ASSAYS[assay]
    constraints = {
        "cases.submitter_id": sorted(cases),
        "cases.project.project_id": ["CPTAC-3"],
        "data_type": [data_type],
        "analysis.workflow_type": [workflow],
        "access": ["open"],
    }
    result = post(GDC, {
        "filters": {"op": "and", "content": [
            {"op": "in", "content": {"field": key, "value": values}}
            for key, values in constraints.items()
        ]},
        "fields": (
            "file_id,associated_entities.entity_submitter_id,associated_entities.entity_type,"
            "cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,"
            "cases.samples.portions.analytes.aliquots.submitter_id"
        ),
        "size": 1000,
    })["data"]
    if len(result["hits"]) != result["pagination"]["total"]:
        raise ValueError("Incomplete GDC file inventory")
    rows = {}
    for item in result["hits"]:
        associated = {
            entity["entity_submitter_id"] for entity in item.get("associated_entities", [])
            if entity["entity_type"] == "aliquot"
        }
        for case in item["cases"]:
            cid = case["submitter_id"]
            allowed = {key.strip() for key in cases[cid].split(",")}
            for sample in case.get("samples", []):
                key = sample["submitter_id"]
                if key not in allowed or sample["sample_type"] != "Primary Tumor":
                    continue
                aliquots = {
                    aliquot["submitter_id"] for portion in sample.get("portions", [])
                    for analyte in portion.get("analytes", []) for aliquot in analyte.get("aliquots", [])
                }
                if associated & aliquots:
                    rows.setdefault((cid, key), set()).add(item["file_id"])
    return rows


def cohort_metadata(study):
    cases = sample_metadata(study)
    rna = linked_files(cases, "rna")
    dna = linked_files(cases, "dna")
    by_case = {}
    for key in rna.keys() & dna.keys():
        if len(rna[key]) == len(dna[key]) == 1:
            by_case.setdefault(key[0], set()).add((next(iter(rna[key])), next(iter(dna[key]))))
    pairs = {key: next(iter(value)) for key, value in by_case.items() if len(value) == 1}
    if len(set(pairs.values())) != len(pairs):
        raise ValueError("Duplicate assay file pair across cases")
    return pairs, len(cases), len(by_case) - len(pairs)


def main():
    cohorts = {label: cohort_metadata(study) for label, study in STUDIES.items()}
    overlap = cohorts["discovery"][0].keys() & cohorts["confirmatory"][0].keys()
    report = {
        "studies": STUDIES,
        "cohorts": {
            label: {
                "primary_gbm_case_metadata": total,
                "ambiguous_file_pairs_excluded": ambiguous,
                "nonoverlapping_paired_case_count": len(pairs.keys() - overlap),
                "manifest_sha256": hashlib.sha256(json.dumps(
                    [(case, *pairs[case]) for case in sorted(pairs.keys() - overlap)],
                    separators=(",", ":"),
                ).encode("utf-8")).hexdigest(),
            }
            for label, (pairs, total, ambiguous) in cohorts.items()
        },
        "overlapping_cases_excluded": len(overlap),
        "assays": ASSAYS,
        "assay_values_read": False,
        "weakest_point": "File matching establishes eligibility only. Gene-level call availability and class counts are still unknown.",
    }
    OUT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()