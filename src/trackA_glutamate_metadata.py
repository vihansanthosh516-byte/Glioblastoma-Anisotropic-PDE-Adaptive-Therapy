"""Read CPTAC metadata and metabolome feature IDs without parsing metabolite intensities."""

import csv
import gzip
import hashlib
import io
import json
import shutil
import zipfile
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
ARCHIVE = OUT / "trackA_cptac_confirmatory_meta_cache.zip"
REPORT = OUT / "trackA_glutamate_metadata_2026-12-11.json"
PDC = "https://pdc.cancer.gov/graphql"
GDC = "https://api.gdc.cancer.gov/files"
STUDIES = {"discovery": "PDC000552", "confirmatory": "PDC000546"}
METABOLITES = {"L-glutamic acid", "L-glutamine"}


def post(url, body):
    request = Request(url, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"})
    with urlopen(request, timeout=30) as response:
        return json.load(response)


def gql(query, field):
    result = post(PDC, {"query": query})
    if result.get("errors"):
        raise ValueError("PDC metadata query failed")
    return result["data"][field]


def sample_metadata(study):
    bio = gql(
        f'{{ biospecimenPerStudy(pdc_study_id:"{study}") {{ '
        'aliquot_submitter_id case_submitter_id sample_submitter_id sample_type } }',
        "biospecimenPerStudy",
    )
    clinic = gql(
        f'{{ clinicalMetadata(pdc_study_id:"{study}") {{ aliquot_submitter_id primary_diagnosis }} }}',
        "clinicalMetadata",
    )
    diagnosis = {v["aliquot_submitter_id"]: v["primary_diagnosis"] for v in clinic}
    return {
        row["case_submitter_id"]: row["sample_submitter_id"]
        for row in bio if row["sample_type"] == "Primary Tumor"
        and diagnosis.get(row["aliquot_submitter_id"]) in {"Glioblastoma", "Glioblastoma multiforme"}
    }


def public_archive():
    if ARCHIVE.exists():
        return ARCHIVE
    rows = gql(
        '{ filesPerStudy(pdc_study_id:"PDC000546", limit:500) {file_name signedUrl {url}} }',
        "filesPerStudy",
    )
    source = next(row for row in rows if row["file_name"] == "Supplementary_Processed_Proteomic_Data_for_PMID-38981438.zip")
    temporary = ARCHIVE.with_suffix(".partial")
    with urlopen(source["signedUrl"]["url"], timeout=60) as response, temporary.open("wb") as stream:
        shutil.copyfileobj(response, stream)
    temporary.replace(ARCHIVE)
    return ARCHIVE


def feature_inventory(path):
    with zipfile.ZipFile(path) as archive:
        member = next(name for name in archive.namelist() if name.endswith("metabolome_pnnl_corrected_known.v4.0.tsv.gz"))
        with io.TextIOWrapper(gzip.GzipFile(fileobj=archive.open(member)), encoding="latin-1") as stream:
            rows = csv.reader(stream, delimiter="\t")
            header = next(rows)
            if header[0] != "Metabolite" or len(set(header[1:])) != len(header) - 1:
                raise ValueError("Unexpected public metabolomics table schema")
            found = Counter(row[0] for row in rows if row and row[0] in METABOLITES)
    return member, set(header[1:]), dict(found)


def rna_metadata(case_ids):
    requested = {
        "cases.submitter_id": sorted(case_ids),
        "cases.project.project_id": ["CPTAC-3"],
        "data_type": ["Gene Expression Quantification"],
        "analysis.workflow_type": ["STAR - Counts"],
        "access": ["open"],
    }
    response = post(GDC, {
        "filters": {"op": "and", "content": [
            {"op": "in", "content": {"field": field, "value": values}}
            for field, values in requested.items()
        ]},
        "fields": (
            "file_id,associated_entities.entity_submitter_id,associated_entities.entity_type,"
            "cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,"
            "cases.samples.portions.analytes.aliquots.submitter_id"
        ),
        "size": 1000,
    })["data"]
    hits = response["hits"]
    if len(hits) != response["pagination"]["total"]:
        raise ValueError("Incomplete GDC metadata response")
    by_pair = {}
    for hit in hits:
        associated = {
            item["entity_submitter_id"] for item in hit.get("associated_entities", [])
            if item["entity_type"] == "aliquot"
        }
        for case in hit["cases"]:
            for sample in case.get("samples", []):
                aliquots = {
                    aliquot["submitter_id"] for portion in sample.get("portions", [])
                    for analyte in portion.get("analytes", []) for aliquot in analyte.get("aliquots", [])
                }
                if sample["sample_type"] == "Primary Tumor" and associated & aliquots:
                    by_pair.setdefault((case["submitter_id"], sample["submitter_id"]), set()).add(hit["file_id"])
    return by_pair


def main():
    archive = public_archive()
    member, columns, features = feature_inventory(archive)
    metadata = {label: sample_metadata(study) for label, study in STUDIES.items()}
    shared = set(metadata["discovery"]) & set(metadata["confirmatory"])
    rna = rna_metadata(set().union(*(set(rows) for rows in metadata.values())))
    counts = {}
    for label, rows in metadata.items():
        suffix = "-TP" if label == "confirmatory" else ""
        matrix_cases = {case for case in rows if case + suffix in columns} - shared
        counts[label] = {
            "primary_gbm_metadata": len(rows),
            "nonoverlapping_primary_gbm_cases_with_metabolome_column": len(matrix_cases),
            "open_rna_same_primary_sample_metadata": sum(
                any((case, sample.strip()) in rna for sample in rows[case].split(",")) for case in matrix_cases
            ),
            "one_rna_file_from_case_sample_metadata": sum(
                len(set().union(*(rna.get((case, sample.strip()), set()) for sample in rows[case].split(",")))) == 1
                for case in matrix_cases
            ),
        }
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    result = {
        "pdc_studies": STUDIES,
        "supplement_sha256": digest,
        "metabolome_member": member,
        "feature_id_rows": features,
        "metabolome_column_count": len(columns),
        "overlapping_primary_gbm_cases": len(shared),
        "counts": counts,
        "matrix_column_mapping": {"discovery": "bare PDC case ID", "confirmatory": "PDC case ID + -TP"},
        "metabolite_values_parsed": False,
        "weakest_point": (
            "RNA and metabolome availability is inferred from sample metadata. Individual "
            "quantitation failures and file-to-aliquot uniqueness remain to be checked."
        ),
    }
    REPORT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()