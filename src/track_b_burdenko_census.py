"""Count chronological triplets in TCIA's open Burdenko clinical metadata."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import date, datetime
import hashlib
import json
from pathlib import Path
import sys


FOLLOW_UP = (
    "Anonym1st_fup", "Anonym2nd_fup", "Anonym3rd_fup", *(
        f"Anonym{number}th_fup" for number in range(4, 11)
    ),
)
PLAN = "AnonymDate of topometric MRI"
RT_END = "AnonymEnd of RT"
REQUIRED = ("AnonymPatientID", "IDH1/2", PLAN, RT_END, *FOLLOW_UP)
INDEX_COLUMNS = ("Patient ID", "Study Date", "Study Description", "Study Instance UID",
                 "Modality", "Series Description")
REQUIRED_SERIES = {"MRCET1", "MR0T2FLAIR"}


def _date(value):
    return datetime.strptime(value, "%m/%d/%y").date() if value else None


def imaging_dates(rows):
    """Index control visits by published coded patient and study date."""
    rows = iter(rows)
    header = next(rows)
    columns = [header.index(label) for label in INDEX_COLUMNS]
    studies = defaultdict(set)
    for row in rows:
        patient, day, study_type, uid, modality, series = (row[i] for i in columns)
        if study_type == "Control visit":
            day = day if type(day) is date else datetime.fromisoformat(str(day)).date()
            key = (patient, day, uid)
            series_names = studies[key]
            if modality == "MR":
                series_names.add(series)
    visits = defaultdict(lambda: {"matched": set(), "qualified": set()})
    for (patient, day, _), series in studies.items():
        visits[patient]["matched"].add(day)
        if REQUIRED_SERIES <= series:
            visits[patient]["qualified"].add(day)
    return dict(visits)


def _tabulate(records, has_index):
    surveillance = Counter()
    planning = Counter()
    chronology_failures = 0
    visit_histogram = Counter()
    pre_or_on_rt_end = 0
    imaging = dict.fromkeys((
        "dated_followups", "dated_followup_study_matches", "dated_followups_with_same_study_sequences",
        "surveillance_only_patients_with_same_study_sequences",
        "surveillance_only_triplets_with_same_study_sequences",
        "post_rt_patients_with_same_study_sequences", "post_rt_triplets_with_same_study_sequences",
        "index_chronology_post_rt_patients", "index_chronology_post_rt_triplets",
    ), 0)
    for followups, plan, end, visits in records:
        dated = [visit for visit in followups if visit is not None]
        visit_histogram[len(dated)] += 1
        if any(later <= earlier for earlier, later in zip(dated, dated[1:])):
            chronology_failures += 1
            continue
        triplets = [
            visits for visits in zip(followups, followups[1:], followups[2:]) if all(visits)
        ]
        post_rt = sum(end is not None and visits[0] > end for visits in triplets)
        surveillance["patients"] += bool(triplets)
        surveillance["triplets"] += len(triplets)
        surveillance["patients_with_triplet_after_recorded_rt_end"] += bool(post_rt)
        surveillance["triplets_after_recorded_rt_end"] += post_rt
        first, second = followups[:2]
        is_planning_triplet = bool(plan and first and second and plan < first < second)
        planning["patients"] += is_planning_triplet
        planning["triplets"] += is_planning_triplet
        pre_or_on_rt_end += bool(is_planning_triplet and end and plan <= end < first)
        if has_index:
            qualified = visits.get("qualified", set())
            matched_dates = visits.get("matched", set())
            matched_triplets = [triplet for triplet in triplets if qualified.issuperset(triplet)]
            matched_post_rt = sum(end is not None and triplet[0] > end for triplet in matched_triplets)
            ordered = sorted(matched_dates)
            index_post_rt = sum(
                end is not None and a > end and qualified.issuperset((a, b, c))
                for a, b, c in zip(ordered, ordered[1:], ordered[2:])
            )
            imaging["dated_followups"] += len(dated)
            imaging["dated_followup_study_matches"] += len(matched_dates.intersection(dated))
            imaging["dated_followups_with_same_study_sequences"] += len(qualified.intersection(dated))
            imaging["surveillance_only_patients_with_same_study_sequences"] += bool(matched_triplets)
            imaging["surveillance_only_triplets_with_same_study_sequences"] += len(matched_triplets)
            imaging["post_rt_patients_with_same_study_sequences"] += bool(matched_post_rt)
            imaging["post_rt_triplets_with_same_study_sequences"] += matched_post_rt
            imaging["index_chronology_post_rt_patients"] += bool(index_post_rt)
            imaging["index_chronology_post_rt_triplets"] += index_post_rt
    return {
        "patients": len(records),
        "dated_followup_count_histogram": dict(sorted(visit_histogram.items())),
        "excluded_nonincreasing_followups": chronology_failures,
        "surveillance_only": {
            key: surveillance[key] for key in (
                "patients", "triplets", "patients_with_triplet_after_recorded_rt_end",
                "triplets_after_recorded_rt_end",
            )
        },
        "planning_plus_two_followups": {
            "patients": planning["patients"],
            "triplets": planning["triplets"],
            "patients_with_planning_on_or_before_rt_end_and_followups_after_rt_end": pre_or_on_rt_end,
        },
        **({"matched_imaging": imaging} if has_index else {}),
    }


def census(rows, imaging=None):
    """Use date and IDH fields only. Return no identifiers or visit dates."""
    patients = set()
    all_records = []
    negative_records = []
    idh_counts = Counter()
    for line, row in enumerate(rows, start=2):
        patient = row["AnonymPatientID"].strip()
        if not patient or patient in patients:
            raise ValueError("duplicate or missing coded patient ID")
        patients.add(patient)
        idh = row.get("IDH1/2", "").strip().lower() or "unknown"
        if idh not in {"negative", "positive", "unknown"}:
            raise ValueError(f"unexpected IDH category at row {line}")
        idh_counts[idh] += 1
        try:
            record = (tuple(_date(row.get(key, "").strip()) for key in FOLLOW_UP),
                      _date(row.get(PLAN, "").strip()), _date(row.get(RT_END, "").strip()),
                      (imaging or {}).get(patient, {}))
        except ValueError:
            raise ValueError(f"unrecognized date at row {line}") from None
        all_records.append(record)
        if idh == "negative":
            negative_records.append(record)
    if not all_records:
        raise ValueError("empty clinical table")
    return {
        "evidence": "clinical_date_metadata_only",
        "qualification": "metadata_counts_pending_labels_qc_overlap_rights_and_custodian_linkage",
        "idh_counts": dict(idh_counts),
        "all": _tabulate(all_records, imaging is not None),
        "idh_negative": _tabulate(negative_records, imaging is not None),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--imaging-index", type=Path)
    args = parser.parse_args()
    imaging = None
    if args.imaging_index:
        from openpyxl import load_workbook

        workbook = load_workbook(args.imaging_index, read_only=True, data_only=True)
        try:
            imaging = imaging_dates(workbook["Metadata"].values)
        finally:
            workbook.close()
    with args.csv.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or any(key not in reader.fieldnames for key in REQUIRED):
            parser.error("missing required TCIA column")
        result = census(({key: row[key] for key in REQUIRED} for row in reader), imaging)
    result["source_sha256"] = hashlib.sha256(args.csv.read_bytes()).hexdigest()
    if args.imaging_index:
        result["imaging_index_sha256"] = hashlib.sha256(args.imaging_index.read_bytes()).hexdigest()
    json.dump(result, sys.stdout, indent=2)
    print()


if __name__ == "__main__":
    main()
