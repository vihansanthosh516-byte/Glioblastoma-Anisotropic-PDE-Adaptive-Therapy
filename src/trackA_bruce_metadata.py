"""Check BRUCE cohort identifiers and public file schema without reading assay values."""

import argparse
import csv
import hashlib
import io
import json
import struct
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output" / "trackA_bruce_metadata_2026-12-11.json"
BUCKET = "https://storage.googleapis.com/pici-bruce-vitessce-public/other/"
METADATA = BUCKET + "metadata_complete.csv"
CELLS = BUCKET + "cell_table_all_merged_thresholded.parquet"
FLOOR = 100
DEV_N = 10
SPLIT_SALT = "trackA-bruce-v1-20261211"
BLIND_COLUMNS = ("fov", "sample_id", "source", "cell_meta_cluster_final_broad", "label", "centroid-0", "centroid-1")
FIELDS = (
    "patient_id", "sample_id", "fov_tumor", "final_diagnosis_simple",
    "idh_status", "site", "recurrence", "MIBI", "NS",
)


def fetch(url, byte_range=None):
    headers = {}
    if byte_range is not None:
        start, end = byte_range
        headers["Range"] = f"bytes={start}-{end}"
        # Avoid reusing a cached response for a different Range.
        url += f"?trackA_metadata_range={start}-{end}"
    with urlopen(Request(url, headers=headers), timeout=30) as response:
        if byte_range is not None and (
            response.status != 206
            or not response.headers.get("Content-Range", "").startswith(f"bytes {start}-{end}/")
        ):
            raise ValueError("Expected the requested byte range only")
        return response.read()


def schema_only():
    with urlopen(Request(CELLS, method="HEAD"), timeout=30) as response:
        size = int(response.headers["Content-Length"])
        generation = response.headers.get("x-goog-generation")
    trailer = fetch(CELLS, (size - 8, size - 1))
    footer_size, magic = struct.unpack("<I4s", trailer)
    if magic != b"PAR1" or footer_size > min(size - 12, 64 * 1024 * 1024):
        raise ValueError("Invalid or oversized Parquet footer")
    footer = fetch(CELLS, (size - 8 - footer_size, size - 9))
    metadata = pq.read_metadata(io.BytesIO(b"PAR1" + footer + trailer))
    return {
        "url": CELLS,
        "generation": generation,
        "bytes": size,
        "schema_fields": metadata.schema.to_arrow_schema().names,
        "total_rows": metadata.num_rows,
        "row_groups": metadata.num_row_groups,
        "assay_values_read": False,
    }


class RemoteParquet(io.RawIOBase):
    """Allow PyArrow to fetch only its selected columns and footer."""

    def __init__(self, size):
        super().__init__()
        self.size = size
        self.position = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=io.SEEK_SET):
        bases = {io.SEEK_SET: 0, io.SEEK_CUR: self.position, io.SEEK_END: self.size}
        self.position = bases[whence] + offset
        if self.position < 0:
            raise ValueError("Cannot seek before the file")
        return self.position

    def read(self, size=-1):
        remaining = max(0, self.size - self.position)
        count = remaining if size < 0 else min(size, remaining)
        if not count:
            return b""
        end = self.position + count - 1
        payload = fetch(CELLS, (self.position, end))
        self.position += len(payload)
        return payload


def eligible_metadata(rows):
    return [
        row for row in rows
        if row["final_diagnosis_simple"] == "GBM"
        and row["idh_status"] == "wild_type"
        and row["MIBI"] == "1"
        and row["fov_tumor"] not in {"", "NA"}
        and row["patient_id"] not in {"", "NA"}
        and row["sample_id"] not in {"", "NA"}
    ]


def blind_qc(rows, size):
    by_fov = {row["fov_tumor"]: row for row in rows}
    if len(rows) != len(by_fov):
        raise ValueError("A FOV has multiple metadata rows")
    with RemoteParquet(size) as source:
        with pq.ParquetFile(source) as dataset:
            frame = dataset.read(columns=list(BLIND_COLUMNS), use_threads=False).to_pandas()
    frame = frame.loc[
        frame["fov"].isin(by_fov)
        & frame["source"].eq("cell_table_tumor")
        & frame["cell_meta_cluster_final_broad"].eq("Tumor")
    ].copy()
    if not frame["sample_id"].eq(frame["fov"].map(lambda fov: by_fov[fov]["sample_id"])).all():
        raise ValueError("Public metadata and cell-table sample IDs disagree")
    if frame.duplicated(["fov", "label"]).any():
        raise ValueError("Tumor panel repeats a cell label within a field")
    frame = frame.dropna(subset=["centroid-0", "centroid-1", "label"])
    per_fov = frame.groupby("fov").size()
    kept = [row for row in rows if per_fov.get(row["fov_tumor"], 0) >= FLOOR]
    return kept


def assign_split(rows):
    patients = {row["patient_id"] for row in rows}
    order = sorted(
        patients, key=lambda patient: (hashlib.sha256(
            (SPLIT_SALT + "|" + patient).encode("utf-8")
        ).digest(), patient),
    )
    dev = set(order[:DEV_N])
    return {
        "dev": [row for row in rows if row["patient_id"] in dev],
        "test": [row for row in rows if row["patient_id"] not in dev],
    }


def counts(rows):
    patient_counts = Counter(row["patient_id"] for row in rows)
    sites = {}
    for site in sorted({row["site"] for row in rows}):
        subset = [row for row in rows if row["site"] == site]
        sites[site] = {
            "patients": len({row["patient_id"] for row in subset}),
            "fovs": len(subset),
        }
    return {
        "patients": len(patient_counts),
        "fovs": len(rows),
        "patients_with_multiple_fovs": sum(n >= 2 for n in patient_counts.values()),
        "site_membership": sites,
        "recurrence": dict(Counter(row["recurrence"] for row in rows)),
    }


def parse_metadata(raw):
    source_rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""))
    if not set(FIELDS).issubset(source_rows.fieldnames):
        raise ValueError("Source metadata fields changed")
    return [{field: row[field].strip() for field in FIELDS} for row in source_rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blind-qc", action="store_true")
    args = parser.parse_args()
    raw = fetch(METADATA)
    rows = parse_metadata(raw)
    gbm = [row for row in rows if row["final_diagnosis_simple"] == "GBM"]
    eligible = [
        row for row in gbm
        if row["fov_tumor"] and row["patient_id"] and row["patient_id"] != "NA"
    ]
    report = {
        "metadata_source": METADATA,
        "metadata_sha256": hashlib.sha256(raw).hexdigest(),
        "fields_read": list(FIELDS),
        "source_diagnosis_values": dict(Counter(row["final_diagnosis_simple"] for row in rows)),
        "gbm_marker_metadata": {
            field: dict(Counter(row[field] for row in gbm))
            for field in ("idh_status", "MIBI", "NS")
        },
        "gbm_with_identifiers": counts(eligible),
        "gbm_with_identifiers_by_mibi": {
            value: counts([row for row in eligible if row["MIBI"] == value])
            for value in sorted({row["MIBI"] for row in eligible})
        },
        "parquet": schema_only(),
        "weakest_point": (
            "Clinical inventory is an upper bound. It does not prove retained malignant-cell "
            "counts, complete assay coverage, or test-set representativeness."
        ),
    }
    strict_rows = eligible_metadata(rows)
    report["confirmed_idh_wt_gbm_mibi"] = counts(strict_rows)
    report["confirmed_idh_wt_gbm_mibi_with_nanostring"] = counts(
        [row for row in strict_rows if row["NS"] == "1"]
    )
    if args.blind_qc:
        kept = blind_qc(strict_rows, report["parquet"]["bytes"])
        report["blind_qc"] = {
            "tumor_cells_required_per_fov": FLOOR,
            "columns_read": list(BLIND_COLUMNS),
            "all": counts(kept),
            "splits": {split: counts(part) for split, part in assign_split(kept).items()},
            "split_salt": SPLIT_SALT,
            "assay_values_read": False,
        }
    OUTPUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
