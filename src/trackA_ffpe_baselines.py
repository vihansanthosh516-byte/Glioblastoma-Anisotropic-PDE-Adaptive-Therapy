"""Outcome-gated evaluation of bulk archival GBM RNA against a DNA-only reference."""

import csv
import gzip
import hashlib
import io
import json
import pickle
import re
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import openpyxl
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import softmax
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from trackA_ffpe_metadata import SOURCE

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output"
METADATA = OUTPUT / "trackA_ffpe_metadata_2026-12-11.json"
RNA = OUTPUT / "trackA_ffpe_rna_cache.csv.gz"
DNA = OUTPUT / "trackA_ffpe_methylation_cache.csv.gz"
REFERENCE = OUTPUT / "trackA_crossnn_brain_reference.pkl"
BASELINE_REPORT = OUTPUT / "trackA_ffpe_dev_baselines_2026-12-11.json"
GEO_DNA = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274910&targ=gsm&form=text&view=quick"
REFERENCE_SHA = "8ae3d464832ad4755e429e67833de17916c2f54ae2fdbfb6eff33fdcd78e626d"
SALT = "trackA-ffpe-A14-20261211|"
CLASSES = ("GBM, MES", "GBM, RTK I", "GBM, RTK II")
MODULES = {
    "mesenchymal": ("CD44", "CHI3L1", "VIM", "SERPINE1", "TGFBI"),
    "myeloid": ("PTPRC", "CD68", "AIF1", "LST1", "TYROBP"),
    "progenitor": ("PDGFRA", "OLIG2", "SOX10", "CSPG4", "DLL3"),
    "astrocytic": ("EGFR", "GFAP", "AQP4", "ALDOC", "SLC1A3"),
    "neuronal": ("RBFOX3", "SNAP25", "SYT1", "SLC17A7", "GAD1"),
}
SEED = 20261211


def eligible_ids():
    with urlopen(SOURCE, timeout=30) as response:
        raw = response.read()
    recorded = json.loads(METADATA.read_text(encoding="utf-8"))
    if hashlib.sha256(raw).hexdigest() != recorded["source_sha256"]:
        raise ValueError("FFPE sample metadata changed since gate")
    workbook = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    rows = workbook.active.iter_rows(min_row=4, max_col=4, values_only=True)
    paired = [
        sample for sample, rna, dna, diagnosis in rows
        if diagnosis and " ".join(diagnosis.split()) == "Glioblastoma, IDH wildtype"
        and str(rna).startswith("GSM") and str(dna).startswith("GSM")
    ]
    workbook.close()
    if len(set(paired)) != len(paired) or len(paired) != recorded["strict_idh_wildtype_gbm_pairs"]:
        raise ValueError("FFPE metadata pair count is inconsistent")
    return sorted(
        paired, key=lambda item: (hashlib.sha256((SALT + item).encode()).digest(), item)
    )


def canonical_sample(value):
    match = re.fullmatch(r"(?:Sample[ ._-]*|X)?([0-9]+)", str(value).strip(), re.IGNORECASE)
    return f"Sample {match[1]}" if match else None


def dna_barcodes():
    with urlopen(GEO_DNA, timeout=30) as response:
        content = response.read().decode("utf-8")
    barcodes = {}
    for entry in content.split("^SAMPLE = ")[1:]:
        title = re.search(r"^!Sample_title = (.+)$", entry, flags=re.MULTILINE)
        barcode = re.search(
            r"^!Sample_characteristics_ch1 = sample_barcode: (.+)$", entry, flags=re.MULTILINE
        )
        if title is None or barcode is None:
            raise ValueError("Incomplete GEO sample barcode metadata")
        name = canonical_sample(title[1])
        key = barcode[1].strip()
        if not name or key in barcodes or name in barcodes.values():
            raise ValueError("Nonunique GEO sample barcode mapping")
        barcodes[key] = name
    if not barcodes:
        raise ValueError("No GEO sample barcodes found")
    return barcodes


def read_columns(path, patients):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream))
    resolve = dna_barcodes().get if path == DNA else canonical_sample
    named = {resolve(item): item for item in header[1:] if resolve(item)}
    if len(named) != len(header) - 1 or not set(patients).issubset(named):
        raise ValueError(f"Unexpected or missing sample columns in {path.name}")
    selected = [named[patient] for patient in patients]
    frame = pd.read_csv(
        path, header=0, names=["feature", *header[1:]], usecols=["feature", *selected],
        dtype={item: np.float32 for item in selected}
    ).set_index("feature")
    if frame.index.has_duplicates:
        raise ValueError(f"Duplicate molecular feature IDs in {path.name}")
    return frame.loc[:, selected].set_axis(patients, axis=1)


def reference_labels(beta):
    with REFERENCE.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != REFERENCE_SHA:
            raise ValueError("CrossNN reference checksum mismatch")
        stream.seek(0)
        state, classifier, probes = pickle.load(stream)
    probe_ids = probes["probe_id"]
    values = beta.reindex(probe_ids).to_numpy(dtype=np.float32)
    finite = np.isfinite(values)
    if np.any((values[finite] < 0) | (values[finite] > 1)):
        raise ValueError("Expected DNA methylation beta values in [0, 1]")
    calls = np.where(finite, np.where(values >= 0.60, 1.0, -1.0), 0.0).astype(np.float32)
    weight = state["layer_out.weight"].cpu().numpy()
    logits = (weight @ calls).T
    order = np.argsort(logits, axis=1)
    unique = logits[np.arange(len(order)), order[:, -1]] > logits[np.arange(len(order)), order[:, -2]]
    eligible = finite.mean(axis=0) >= 0.65
    label = classifier.classes_[order[:, -1]]
    keep = unique & eligible & np.isin(label, CLASSES)
    return pd.Series(label[keep], index=beta.columns[keep]), {
        "reference_coverage_pass": int(eligible.sum()),
        "reference_label_pass": int(keep.sum()),
        "median_probe_coverage": float(np.median(finite.mean(axis=0))),
    }


def read_split(patients):
    rna = read_columns(RNA, patients).T
    beta = read_columns(DNA, patients)
    labels, qc = reference_labels(beta)
    observed = np.isfinite(rna.to_numpy())
    usable = observed.any(axis=1) & (rna.fillna(0).to_numpy() > 0).any(axis=1)
    labels = labels.loc[labels.index.isin(rna.index[usable])]
    return rna.loc[labels.index], labels, qc


def module_features(rna):
    ranks = rna.rank(axis=1, pct=True)
    module_values = {}
    for name, markers in MODULES.items():
        present = [marker for marker in markers if marker in ranks.columns]
        if len(present) < 3:
            raise ValueError(f"Insufficient genes for module {name}")
        module_values[name] = ranks[present].mean(axis=1)
    return pd.DataFrame(module_values, index=rna.index)


def label_indices(labels):
    return np.array([CLASSES.index(label) for label in labels])


def brier(probabilities, labels):
    targets = np.eye(len(CLASSES))[label_indices(labels)]
    return np.square(np.asarray(probabilities) - targets).sum(axis=1)


def variable_genes(train):
    log = np.log1p(train)
    present = log.columns[log.notna().all()]
    variance = log[present].var().rename("variance").rename_axis("gene").reset_index()
    return variance.sort_values(["variance", "gene"], ascending=[False, True])["gene"].head(500).tolist()


def logistic():
    return LogisticRegression(C=1, max_iter=5000, random_state=SEED)


def centroid_predictions(train, labels, test):
    class_ids = label_indices(labels)
    centroids = np.stack([train[class_ids == label].mean(axis=0) for label in range(len(CLASSES))])

    def logits(matrix):
        return -np.square(matrix[:, None, :] - centroids[None, :, :]).mean(axis=2)

    dev_logits = logits(train)

    def loss(log_temperature):
        probs = softmax(dev_logits / np.exp(log_temperature), axis=1)
        return float(-np.log(np.maximum(probs[np.arange(len(labels)), class_ids], 1e-15)).mean())

    temperature = minimize_scalar(loss, method="bounded", bounds=(-5, 5))
    if not temperature.success:
        raise RuntimeError("Centroid temperature fit failed")
    return softmax(logits(test) / np.exp(temperature.x), axis=1)


def baseline_predictions(train, labels, test):
    frequencies = (labels.value_counts().reindex(CLASSES, fill_value=0).to_numpy() + 1)
    result = {"prevalence": np.tile(frequencies / frequencies.sum(), (len(test), 1))}
    genes = variable_genes(train)
    train_log = np.log1p(train[genes].to_numpy())
    test_log = np.log1p(test[genes].fillna(0).to_numpy())
    scaler = StandardScaler().fit(train_log)
    x_train, x_test = scaler.transform(train_log), scaler.transform(test_log)
    result["log_centroid"] = centroid_predictions(x_train, labels, x_test)
    train_rank = train.rank(axis=1, pct=True)[genes].to_numpy()
    test_rank = test.rank(axis=1, pct=True)[genes].fillna(0.5).to_numpy()
    result["rank_centroid"] = centroid_predictions(train_rank, labels, test_rank)

    class_ids = label_indices(labels)
    result["gene_l2"] = logistic().fit(x_train, class_ids).predict_proba(x_test)
    elastic = LogisticRegression(
        C=1, l1_ratio=0.5, solver="saga", max_iter=5000, random_state=SEED
    )
    result["gene_elastic_net"] = elastic.fit(x_train, class_ids).predict_proba(x_test)
    forest = RandomForestClassifier(
        n_estimators=300, min_samples_leaf=3, random_state=SEED, n_jobs=2
    )
    result["gene_forest"] = forest.fit(x_train, class_ids).predict_proba(x_test)
    modules_train = module_features(train)
    modules_test = module_features(test)
    modules_scaler = StandardScaler().fit(modules_train)
    result["flat_module_l2"] = logistic().fit(
        modules_scaler.transform(modules_train), class_ids
    ).predict_proba(modules_scaler.transform(modules_test))
    return result


def development_errors(rna, labels, predictor):
    fold_gen = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
    records = []
    for train, validation in fold_gen.split(rna, labels):
        models = predictor(rna.iloc[train], labels.iloc[train], rna.iloc[validation])
        errors = {name: brier(probs, labels.iloc[validation]) for name, probs in models.items()}
        records.append(pd.DataFrame(errors, index=labels.iloc[validation].index))
    return pd.concat(records).loc[labels.index]


def main():
    development = eligible_ids()[:36]
    rna, labels, qc = read_split(development)
    class_counts = labels.value_counts().reindex(CLASSES, fill_value=0)
    eligible = len(labels) >= 25 and class_counts.min() >= 5
    report = {
        "stage": "development baseline screen",
        "test_assay_columns_projected": False,
        "development_metadata_count": len(development),
        "development_scored_count": len(labels),
        "development_classes": class_counts.to_dict(),
        "dna_reference_qc": qc,
        "development_eligible": bool(eligible),
        "weakest_point": (
            "Reference is a single fixed methylation classifier. All data are from one "
            "archival cohort. RNA and DNA assay quality may affect the apparent agreement."
        ),
    }
    if eligible:
        losses = development_errors(rna, labels, baseline_predictions).mean()
        report.update({
            "baseline_brier_sum": losses.to_dict(),
            "best_baseline": str(losses.idxmin()),
            "best_baseline_brier_sum": float(losses.min()),
            "stop_for_saturation": bool(losses.min() < 0.10),
        })
    BASELINE_REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()