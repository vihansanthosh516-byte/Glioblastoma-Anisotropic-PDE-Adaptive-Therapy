import csv
from datetime import date
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from openpyxl import Workbook

from src.track_b_burdenko_census import FOLLOW_UP, INDEX_COLUMNS, PLAN, REQUIRED, RT_END, census, imaging_dates


def row(subject, dates, *, idh="negative"):
    return {
        "AnonymPatientID": subject,
        "IDH1/2": idh,
        PLAN: "1/1/20",
        RT_END: "2/1/20",
        **dict(zip(FOLLOW_UP, dates)),
    }


class BurdenkoCensusTest(unittest.TestCase):
    def test_separate_planning_and_surveillance_triplets(self):
        result = census([
            row("one", ["3/1/20", "4/1/20", "5/1/20"]),
            row("two", ["3/1/20", "4/1/20"]),
            row("three", ["3/1/20", "4/1/20", "5/1/20"], idh=""),
        ])
        counts = result["idh_negative"]
        self.assertEqual(counts["patients"], 2)
        self.assertEqual(counts["surveillance_only"]["patients"], 1)
        self.assertEqual(counts["surveillance_only"]["triplets"], 1)
        self.assertEqual(counts["planning_plus_two_followups"]["patients"], 2)
        self.assertEqual(counts["planning_plus_two_followups"]["triplets"], 2)
        self.assertEqual(result["all"]["surveillance_only"]["patients"], 2)

    def test_gap_does_not_create_new_adjacency(self):
        result = census([row("one", ["3/1/20", "", "5/1/20", "6/1/20"])])
        self.assertEqual(result["all"]["surveillance_only"]["patients"], 0)

    def test_invalid_chronology_and_missing_rt_reported(self):
        missing_rt = row("two", ["3/1/20", "4/1/20", "5/1/20"])
        missing_rt[RT_END] = ""
        result = census([row("one", ["3/1/20", "2/1/20", "5/1/20"]), missing_rt])
        self.assertEqual(result["all"]["excluded_nonincreasing_followups"], 1)
        counts = result["all"]["surveillance_only"]
        self.assertEqual(counts["patients"], 1)
        self.assertEqual(counts["patients_with_triplet_after_recorded_rt_end"], 0)

    def test_duplicate_patient_fails_without_printing_id(self):
        data = row("coded-person", ["3/1/20"])
        with self.assertRaisesRegex(ValueError, "^duplicate or missing coded patient ID$"):
            census([data, data])

    def test_empty_input_cannot_look_like_a_zero_yield_cohort(self):
        with self.assertRaisesRegex(ValueError, "empty clinical table"):
            census([])

    def test_sequences_must_be_in_same_study_and_match_consecutive_dates(self):
        sheet = Workbook().active
        sheet.append([
            "Patient ID", "Study Date", "Study Description", "Study Instance UID",
            "Modality", "Series Description",
        ])
        for month in range(3, 7):
            for seq in ("MRCET1", "MR0T2FLAIR"):
                # An alternate study UID prevents cross-study sequence pooling.
                uid = "separate" if month == 4 and seq == "MR0T2FLAIR" else f"{month}-study"
                sheet.append(["one", date(2020, month, 1), "Control visit", uid, "MR", seq])
        data = row("one", ["3/1/20", "4/1/20", "5/1/20", "6/1/20"])
        index = imaging_dates(sheet.values)
        self.assertNotIn(date(2020, 4, 1), index["one"]["qualified"])
        counts = census([data], index)["idh_negative"]["matched_imaging"]
        self.assertEqual(counts["dated_followup_study_matches"], 4)
        self.assertEqual(counts["dated_followups_with_same_study_sequences"], 3)
        self.assertEqual(counts["surveillance_only_triplets_with_same_study_sequences"], 0)

    def test_cli_outputs_only_counts_and_hashes(self):
        with TemporaryDirectory() as tmp:
            clinical = Path(tmp) / "clinical.csv"
            imaging = Path(tmp) / "index.xlsx"
            with clinical.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=[*REQUIRED, "Response_1st_fup"])
                writer.writeheader()
                writer.writerow({**row("coded-person", ["3/1/20", "4/1/20", "5/1/20"]),
                                 "Response_1st_fup": "unused-outcome"})
            workbook = Workbook()
            workbook.active.title = "Metadata"
            workbook.active.append(INDEX_COLUMNS)
            for month in range(3, 6):
                for series in ("MRCET1", "MR0T2FLAIR"):
                    workbook.active.append(["coded-person", f"2020-{month:02d}-01",
                                            "Control visit", str(month), "MR", series])
            workbook.save(imaging)
            completed = subprocess.run(
                [sys.executable, "-m", "src.track_b_burdenko_census", str(clinical),
                 "--imaging-index", str(imaging)],
                check=True, capture_output=True, text=True,
            )
        result = json.loads(completed.stdout)
        counts = result["idh_negative"]["matched_imaging"]
        self.assertEqual(counts["post_rt_patients_with_same_study_sequences"], 1)
        self.assertEqual(counts["index_chronology_post_rt_patients"], 1)
        self.assertEqual(len(result["imaging_index_sha256"]), 64)
        self.assertNotIn("coded-person", completed.stdout)
        self.assertNotIn("unused-outcome", completed.stdout)
