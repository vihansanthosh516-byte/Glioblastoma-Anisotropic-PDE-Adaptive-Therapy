"""Count paired RNA/methylation assay accessions in the public FFPE sample table."""

import hashlib
import io
import json
from collections import Counter
from pathlib import Path
from urllib.request import urlopen

import openpyxl

ROOT = Path(__file__).resolve().parents[1]
SOURCE = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41597-025-04597-6/"
    "MediaObjects/41597_2025_4597_MOESM1_ESM.xlsx"
)
OUT = ROOT / "output" / "trackA_ffpe_metadata_2026-12-11.json"


def main():
    with urlopen(SOURCE, timeout=30) as response:
        raw = response.read()
    workbook = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    rows = workbook.active.iter_rows(min_row=3, max_col=4, values_only=True)
    if next(rows) != ("Sample", "RNA-seq", "Methylation beadchips", "Diagnosis"):
        raise ValueError("Unexpected public metadata schema")

    counts = Counter()
    seen = set()
    for sample, rna, methylation, diagnosis in rows:
        if not sample or not diagnosis or not str(sample).startswith("Sample "):
            continue
        if sample in seen:
            raise ValueError("Duplicate human sample ID")
        seen.add(sample)
        if not str(rna).startswith("GSM") or not str(methylation).startswith("GSM"):
            continue
        counts[" ".join(diagnosis.split())] += 1
    workbook.close()

    result = {
        "source": SOURCE,
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "paired_by_author_diagnosis": dict(sorted(counts.items())),
        "strict_idh_wildtype_gbm_pairs": counts["Glioblastoma, IDH wildtype"],
        "diagnosis_or_accession_fields_only": True,
        "subtype_label_in_source": False,
        "weakest_point": (
            "Metadata count is an upper bound. No methylation classifier accuracy, "
            "subclass labels, or RNA quality outcomes were read."
        ),
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()