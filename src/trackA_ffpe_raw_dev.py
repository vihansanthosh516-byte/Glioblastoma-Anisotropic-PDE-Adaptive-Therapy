"""Recover A14 development DNA scores from public raw arrays using published preprocessing."""

import argparse
import hashlib
import io
import json
import os
import pickle
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import openpyxl
import pandas as pd

from trackA_ffpe_baselines import (
    CLASSES, METADATA, OUTPUT, REFERENCE, REFERENCE_SHA, RNA, SOURCE,
    baseline_predictions, development_errors, dna_barcodes, eligible_ids,
    read_columns, reference_labels,
)

RNA_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272042/suppl/GSE272042_tpmALL.csv.gz"
RNA_SHA = "512aa69b2820e10207e48962cf14372bbb28dffbd61246b390eb4e9e08c857d2"
REFERENCE_URL = (
    "https://gitlab.com/euskirchen-lab/crossnn/-/raw/"
    "26e4db9bf9c16711aa834f2e944a84a920baccc7/models/Capper_et_al_NN.pkl"
)
RAW = OUTPUT / "trackA_ffpe_raw_dev_cache"
REPORT = OUTPUT / "trackA_ffpe_raw_dev_baselines_2026-12-11.json"
R_PREPROCESSOR = Path(__file__).with_name("trackA_ffpe_preprocess.R")


def specimen_files(patients):
    with urlopen(SOURCE, timeout=30) as response:
        raw = response.read()
    if hashlib.sha256(raw).hexdigest() != json.loads(METADATA.read_text())["source_sha256"]:
        raise ValueError("Unexpected specimen inventory hash")
    workbook = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    dna_barcodes_by_patient = {sample: barcode for barcode, sample in dna_barcodes().items()}
    rows = workbook.active.iter_rows(min_row=4, max_col=4, values_only=True)
    entries = {
        sample: (accession, dna_barcodes_by_patient[sample])
        for sample, _, accession, _ in rows if sample in patients
    }
    workbook.close()
    if set(entries) != set(patients) or len(set(entries.values())) != len(patients):
        raise ValueError("Incomplete sample-to-array map")
    return entries


def fetch_file(url, destination):
    if destination.exists():
        return
    temporary = destination.with_suffix(".partial")
    subprocess.run(
        ["curl.exe", "-fsSL", "--retry", "2", "--max-time", "90", url, "-o", str(temporary)],
        check=True,
    )
    temporary.replace(destination)


def download(entry):
    accession, barcode = entry
    series_folder = accession[:-3] + "nnn"
    root = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{series_folder}/{accession}/suppl/"
    for channel in ("Red", "Grn"):
        name = f"{accession}_{barcode}_{channel}.idat.gz"
        fetch_file(root + name, RAW / name)


def preprocessor(rscript, entries):
    with REFERENCE.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != REFERENCE_SHA:
            raise ValueError("Unexpected model checksum")
        stream.seek(0)
        _, _, probes = pickle.load(stream)
    probe_file = RAW / "probe_ids.txt"
    probes["probe_id"].to_csv(probe_file, index=False, header=False)
    samples = pd.Series(
        {patient: str(RAW / f"{accession}_{barcode}") for patient, (accession, barcode) in entries.items()}
    )
    expected_bytes = 4 * len(probes)

    def valid(sample):
        path = RAW / f"{sample}.bin"
        return path.is_file() and path.stat().st_size == expected_bytes

    def process(partition):
        ordinal, part = partition
        source = RAW / f"sample_paths_{ordinal}.tsv"
        part.rename_axis("sample").rename("basename").to_csv(source, sep="\t")
        env = os.environ.copy()
        old_libraries = env.get("R_LIBS_USER", "")
        env["R_LIBS_USER"] = os.pathsep.join(
            entry for entry in (str(OUTPUT / "trackA_R_library"), old_libraries) if entry
        )
        result = subprocess.run(
            [rscript, "--vanilla", str(R_PREPROCESSOR), str(source), str(probe_file), str(RAW)],
            env=env,
        )
        if not all(valid(sample) for sample in part.index):
            raise RuntimeError(f"R did not finish binary outputs for partition {ordinal} (exit {result.returncode})")

    pending = samples.loc[[sample for sample in samples.index if not valid(sample)]]
    if not pending.empty:
        parts = [pending.iloc[i::3] for i in range(3)]
        with ThreadPoolExecutor(max_workers=3) as executor:
            list(executor.map(process, ((i, part) for i, part in enumerate(parts) if len(part))))
    return pd.DataFrame(
        {sample: np.fromfile(RAW / f"{sample}.bin", dtype="<f4") for sample in entries},
        index=probes["probe_id"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript", default=shutil.which("Rscript"))
    parser.add_argument("--download-only", action="store_true")
    args = parser.parse_args()
    patients = eligible_ids()[:36]
    RAW.mkdir(exist_ok=True)
    entries = specimen_files(patients)
    with ThreadPoolExecutor(max_workers=8) as executor:
        list(executor.map(download, entries.values()))
    if args.download_only:
        return
    if not args.rscript:
        parser.error("Rscript with minfi is required and was not found")
    fetch_file(RNA_URL, RNA)
    fetch_file(REFERENCE_URL, REFERENCE)
    with RNA.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != RNA_SHA:
            raise ValueError("Unexpected RNA export checksum")
    rna = read_columns(RNA, patients).T
    beta = preprocessor(args.rscript, entries).loc[:, patients]
    labels, qc = reference_labels(beta)
    usable = (rna.fillna(0) > 0).any(axis=1)
    labels = labels.loc[labels.index.isin(rna.index[usable])]
    counts = labels.value_counts().reindex(CLASSES, fill_value=0)
    pass_qc = len(labels) >= 25 and counts.min() >= 5
    report = {
        "stage": "raw development screen",
        "test_assay_columns_projected": False,
        "development_metadata_count": len(patients),
        "development_scored_count": len(labels),
        "development_classes": counts.to_dict(),
        "dna_reference_qc": qc,
        "development_eligible": bool(pass_qc),
        "weakest_point": "Single-site archival FFPE cohort and one operational methylation reference.",
    }
    if pass_qc:
        loss = development_errors(rna.loc[labels.index], labels, baseline_predictions).mean()
        report.update({
            "baseline_brier_sum": loss.to_dict(),
            "best_baseline": str(loss.idxmin()),
            "best_baseline_brier_sum": float(loss.min()),
            "stop_for_saturation": bool(loss.min() < 0.10),
        })
    REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()