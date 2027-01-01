"""Compare MESlike2 RNA in paired higher and lower CNI biopsies from STEMRI."""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from integration_mathur_mes2 import MODULE_HASH, digest, summarize

FLAIR = {"tumor region: (1) FLAIR/CNI-": "low", "tumor region: (2) FLAIR/CNI+": "high"}
METADATA_HASH = "05891c91c4308eeffc2d81d87ec8d316e07bba0d84d307b368b16ce5894d5229"


def read_metadata(path):
    if digest(path) != METADATA_HASH:
        raise ValueError("STEMRI metadata do not match the audited release")
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        fields = {}
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            if row[0].startswith("!series_matrix_table_begin"):
                break
            if row[0] == "!Sample_title":
                fields["titles"] = row[1:]
            if row[0] == "!Sample_characteristics_ch1" and len(row) > 1:
                if row[1].startswith("individual: "):
                    fields["patients"] = row[1:]
                if row[1].startswith("tumor region: "):
                    fields["regions"] = row[1:]
    rows = list(zip(fields["titles"], fields["patients"], fields["regions"], strict=True))
    specimens = {title.removesuffix(" biopsy"): (patient, FLAIR.get(region))
                 for title, patient, region in rows}
    if len(specimens) != 51 or len(rows) != 51 or any(not patient for patient, _ in specimens.values()):
        raise ValueError("Missing, duplicate or unlabeled STEMRI specimens")
    return specimens


def read_scores(path, specimens, genes):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows)[1:]
        names = [name.removesuffix(".genes.results") for name in header]
        if len(names) != len(specimens) or set(names) != specimens.keys():
            raise ValueError("Count-table columns do not exactly match the STEMRI metadata")
        totals = np.zeros(len(names))
        by_gene = defaultdict(lambda: np.zeros(len(names)))
        for row in rows:
            key, *counts = row
            if len(counts) != len(names):
                raise ValueError("Count row has a different width than the header")
            values = np.asarray(counts, dtype=float)
            if not np.all(np.isfinite(values) & (values >= 0)):
                raise ValueError("Count row has non-finite or negative values")
            totals += values
            symbol = key.partition("_")[2]
            if symbol in genes:
                by_gene[symbol] += values
    if not np.all(totals > 0) or len(by_gene) < 40:
        raise ValueError("Empty library or fewer than 40 MESlike2 genes matched")
    score = np.log2(1 + (np.asarray(list(by_gene.values())) / totals) * 1_000_000).mean(axis=0)
    return dict(zip(names, score.tolist(), strict=True)), len(by_gene)


def paired_effects(specimens, scores):
    groups = defaultdict(lambda: {"low": [], "high": []})
    for name, (patient, region) in specimens.items():
        if region is not None:
            groups[patient][region].append(scores[name])
    pairs = [group for group in groups.values() if group["low"] and group["high"]]
    differences = [float(np.mean(group["high"]) - np.mean(group["low"])) for group in pairs]
    return {
        "biopsies_in_pairs": sum(len(group["low"]) + len(group["high"]) for group in pairs),
        "primary": summarize(differences),
        "patient_differences_sorted": sorted(differences),
        "leave_one_patient_out_medians": sorted(
            float(np.median(differences[:i] + differences[i+1:])) for i in range(len(differences))
        ) if len(differences) > 1 else [],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("metadata", "counts", "module", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    if digest(args.module) != MODULE_HASH:
        raise ValueError("Neftel signature does not match the prespecified file")
    with args.module.open(encoding="utf-8", newline="") as handle:
        genes = {row["MESlike2"] for row in csv.DictReader(handle, delimiter="\t") if row["MESlike2"]}
    specimens = read_metadata(args.metadata)
    scores, matched = read_scores(args.counts, specimens, genes)
    result = {
        "sequenced_biopsies": len(specimens),
        "sequenced_patients": len({patient for patient, _ in specimens.values()}),
        "matched_genes": matched,
        "counts_sha256": digest(args.counts),
        **paired_effects(specimens, scores),
    }
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
