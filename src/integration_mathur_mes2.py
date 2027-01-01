"""Run the fixed Mathur MRI-geometry and bulk MESlike2 pilot (local input files)."""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from math import comb
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy.stats import binomtest

MODULE_HASH = "046905b6ba1e336f28c9c4dca9e8a2fa8f05cd011c2508cf2d8a78826545ce25"
METADATA_HASH = "e8e7df0a51c3cfaedd8da54051d9386cb1f18b1ddac44e961380b96d75e1f00f"


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def finite(value):
    return isinstance(value, (int, float)) and np.isfinite(value)


def read_metadata(path):
    if digest(path) != METADATA_HASH:
        raise ValueError("Mathur Table S1 does not match the audited release")
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = workbook["B. Sample information"].iter_rows(min_row=3, values_only=True)
        header = next(rows)
        required = {"ID", "Patient", "Dist", "Purity", "CEL", "RNA-Seq", "Estimated tumor nuclei (%)"}
        if not required.issubset(header):
            raise ValueError("Unexpected Mathur Table S1 columns")
        selected = {}
        for values in rows:
            row = dict(zip(header, values))
            if row["RNA-Seq"] != "Yes" or row["CEL"] not in ("Yes", "No"):
                continue
            if not all(finite(row[key]) and 0 <= row[key] <= 1 for key in ("Dist", "Purity")):
                continue
            if not row["ID"] or not row["Patient"] or row["ID"] in selected:
                raise ValueError("Missing or duplicate Mathur biopsy identifier")
            selected[row["ID"]] = row
        return selected
    finally:
        workbook.close()


def read_scores(path, biopsies, genes):
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        sheets = [name for name in workbook.sheetnames if name.strip().startswith("A.")]
        if len(sheets) != 1:
            raise ValueError("Could not identify Table S5 expression sheet A")
        rows = workbook[sheets[0]].values
        for header in rows:
            if sum(value in biopsies for value in header) >= len(biopsies) // 2:
                break
        else:
            raise ValueError("Could not match biopsy identifiers in Table S5")
        columns = {value: index for index, value in enumerate(header) if value in biopsies}
        if len(columns) != sum(value in biopsies for value in header):
            raise ValueError("Duplicate biopsy columns in Table S5")
        field = next(
            (index for index, name in enumerate(header)
             if str(name).strip().lower() in {"gene", "gene_symbol", "gene symbol", "symbol",
                                             "gene name", "gene_name", "hgnc_symbol"}),
            None,
        )
        if field is None:
            raise ValueError("Could not identify the gene symbol column in Table S5")

        matched = defaultdict(list)
        for row in rows:
            gene = row[field]
            if gene in genes:
                matched[gene].append([row[index] if finite(row[index]) else np.nan
                                      for index in columns.values()])
        if len(matched) < 40:
            raise ValueError("Fewer than 40 of the 50 MESlike2 genes matched")
        gene_scores = [np.mean(values, axis=0) for values in matched.values()]
        means = np.mean(gene_scores, axis=0)
        scores = {key: float(value) for key, value in zip(columns, means) if np.isfinite(value)}
        return scores, {
            "matched_genes": len(matched),
            "duplicate_gene_symbols": sum(len(rows) > 1 for rows in matched.values()),
            "matched_biopsies": len(columns),
            "complete_biopsies": len(scores),
        }
    finally:
        workbook.close()


def slope(values, purity=None):
    response = values["score"]
    predictors = [np.ones(len(response)), values["distance"]]
    if purity is not None:
        for key in (purity, "enhancement"):
            if np.ptp(values[key]) > 0:
                predictors.append(values[key])
    design = np.column_stack(predictors)
    if len(response) <= design.shape[1]:
        return None
    coefficients, _, rank, _ = np.linalg.lstsq(design, response, rcond=None)
    if rank < design.shape[1]:
        return None
    return float(coefficients[1] * 0.25)


def summarize(slopes):
    ordered = sorted(slopes)
    n = len(ordered)
    if n == 0:
        raise ValueError("No estimable patient slopes")
    lower = next(
        (k for k in range(n // 2, 0, -1)
         if 2 * sum(comb(n, j) for j in range(k)) / (2 ** n) <= 0.05),
        None,
    )
    negative = int(sum(value < 0 for value in ordered))
    positive = int(sum(value > 0 for value in ordered))
    interval = None if lower is None else [ordered[lower - 1], ordered[n - lower]]
    return {
        "patients": n,
        "negative": negative,
        "positive": positive,
        "zero": n - negative - positive,
        "median": float(np.median(ordered)),
        "median_interval_at_least_95pct": interval,
        "sign_test_two_sided_p": (
            float(binomtest(negative, negative + positive, 0.5).pvalue)
            if negative + positive else None
        ),
    }


def evaluate(patients):
    per_patient = []
    for values in patients:
        primary = slope(values, "genomic_purity")
        if primary is None:
            continue
        deleted = [
            slope({key: np.delete(column, i) for key, column in values.items()}, "genomic_purity")
            for i in range(len(values["score"]))
        ]
        estimable = [value for value in deleted if value is not None]
        pathology_rows = np.isfinite(values["histology"])
        paired = {key: column[pathology_rows] for key, column in values.items()}
        histology = slope(paired, "histology") if np.any(pathology_rows) else None
        genomic = slope(paired, "genomic_purity") if np.any(pathology_rows) else None
        per_patient.append({
            "biopsies": len(values["score"]),
            "adjusted": primary,
            "unadjusted": slope(values),
            "deletions_estimable": len(estimable),
            "deletions_preserving_sign": int(sum(np.sign(value) == np.sign(primary) for value in estimable)),
            "histology_biopsies": int(np.count_nonzero(pathology_rows)),
            "histology_adjusted": histology,
            "genomic_adjusted_same_rows": genomic,
        })
    adjusted = [row["adjusted"] for row in per_patient]
    matched = [row for row in per_patient
               if row["histology_adjusted"] is not None and row["genomic_adjusted_same_rows"] is not None]
    return {
        "primary": summarize(adjusted),
        "unadjusted": summarize([row["unadjusted"] for row in per_patient]),
        "leave_one_patient_out_medians": [
            float(np.median(adjusted[:i] + adjusted[i + 1:])) for i in range(len(adjusted))
        ] if len(adjusted) > 1 else [],
        "histology_sensitivity": {
            "biopsies": sum(row["histology_biopsies"] for row in matched),
            "histology": summarize([row["histology_adjusted"] for row in matched]),
            "genomic_on_same_biopsies": summarize([row["genomic_adjusted_same_rows"] for row in matched]),
        } if matched else None,
        "patients_sorted_by_adjusted_slope": sorted(per_patient, key=lambda row: row["adjusted"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("metadata", "expression", "module", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    if digest(args.module) != MODULE_HASH:
        raise ValueError("Neftel signature does not match the prespecified file")
    with args.module.open(encoding="utf-8", newline="") as handle:
        genes = {row["MESlike2"] for row in csv.DictReader(handle, delimiter="\t") if row["MESlike2"]}
    if len(genes) != 50:
        raise ValueError("Expected 50 unique MESlike2 genes")
    metadata = read_metadata(args.metadata)
    scores, audit = read_scores(args.expression, metadata, genes)
    by_patient = defaultdict(list)
    for biopsy, score in scores.items():
        row = metadata[biopsy]
        estimate = row["Estimated tumor nuclei (%)"]
        by_patient[row["Patient"]].append((
            score, row["Dist"], row["Purity"], float(row["CEL"] == "Yes"),
            estimate / 100 if finite(estimate) else np.nan,
        ))
    fields = ("score", "distance", "genomic_purity", "enhancement", "histology")
    patients = [dict(zip(fields, np.asarray(rows).T)) for rows in by_patient.values()]
    result = {
        "biopsies_metadata_eligible": len(metadata),
        "join": audit,
        "expression_sha256": digest(args.expression),
        **evaluate(patients),
    }
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
