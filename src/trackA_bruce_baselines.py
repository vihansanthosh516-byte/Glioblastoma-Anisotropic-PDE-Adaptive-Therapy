"""Run the preregistered BRUCE comparators on development patients only."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import minimize_scalar
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

from trackA_bruce_metadata import (
    BLIND_COLUMNS, FLOOR, METADATA, RemoteParquet, assign_split,
    blind_qc, eligible_metadata, fetch, parse_metadata,
)

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output"
PREFLIGHT = OUTPUT / "trackA_bruce_metadata_2026-12-11.json"
BASELINES = OUTPUT / "trackA_bruce_dev_baselines_2026-12-11.json"
ASSAY = ("B7H3_func", "EGFR_func")
POINT_COMPARATORS = (
    "patient_independence", "field_independence", "tile_independence",
    "tile_midpoint", "patient_common_odds", "tile_common_odds",
    "ecological_regression", "bounded_ridge",
)


def tiles_for_field(field):
    for width in (256, 512, 1024):
        coordinates = np.floor(field[["centroid-0", "centroid-1"]].to_numpy() / width)
        _, tile = np.unique(coordinates, axis=0, return_inverse=True)
        if np.bincount(tile).min() >= 25:
            return tile
    return np.zeros(len(field), dtype=int)


def development_tables():
    preflight = json.loads(PREFLIGHT.read_text(encoding="utf-8"))
    raw = fetch(METADATA)
    if hashlib.sha256(raw).hexdigest() != preflight["metadata_sha256"]:
        raise ValueError("BRUCE metadata does not match the gate")
    size = preflight["parquet"]["bytes"]
    rows = eligible_metadata(parse_metadata(raw))
    split = assign_split(blind_qc(rows, size))
    dev = split["dev"]
    if len({row["patient_id"] for row in dev}) != 10:
        raise ValueError("Unexpected development size")
    mapping = {row["fov_tumor"]: row["patient_id"] for row in dev}

    with RemoteParquet(size) as source:
        with pq.ParquetFile(source) as dataset:
            # A public archive has shared row groups. First select eligible row indices
            # from blind identifiers. Once decoded, discard all other assay rows before
            # conversion, aggregation, or access by the evaluator.
            identifiers = dataset.read(columns=list(BLIND_COLUMNS), use_threads=False).to_pandas()
            keep = (
                identifiers["fov"].isin(mapping)
                & identifiers["source"].eq("cell_table_tumor")
                & identifiers["cell_meta_cluster_final_broad"].eq("Tumor")
                & identifiers[["centroid-0", "centroid-1", "label"]].notna().all(axis=1)
            )
            indices = np.flatnonzero(keep.to_numpy())
            assay = dataset.read(columns=list(ASSAY), use_threads=False).take(pa.array(indices))
    cells = identifiers.iloc[indices].reset_index(drop=True)
    cells = pd.concat([cells, assay.to_pandas()], axis=1)

    fields = []
    for field_id, field in cells.groupby("fov", sort=True):
        valid = field.loc[field[list(ASSAY)].isin([0, 1]).all(axis=1)].copy()
        if len(valid) < FLOOR or len(valid) / len(field) < 0.95:
            continue
        valid["tile"] = tiles_for_field(valid)
        valid["joint"] = valid[ASSAY[0]] * valid[ASSAY[1]]
        tiles = valid.groupby("tile").agg(
            n=("label", "size"), a=(ASSAY[0], "sum"),
            b=(ASSAY[1], "sum"), joint=("joint", "sum"),
        ).reset_index(drop=True)
        tiles["fov"] = field_id
        tiles["patient"] = mapping[field_id]
        fields.append(tiles)
    if not fields:
        raise ValueError("No development fields with valid paired protein calls")
    return pd.concat(fields, ignore_index=True)


def bounds(a, b):
    return np.maximum(0, a + b - 1), np.minimum(a, b)


def joint_probability(a, b, log_odds):
    lo, hi = bounds(a, b)
    for _ in range(42):
        mid = (lo + hi) / 2
        higher = mid * (1 - a - b + mid) < np.exp(log_odds) * (a - mid) * (b - mid)
        lo, hi = np.where(higher, mid, lo), np.where(higher, hi, mid)
    return (lo + hi) / 2


def fit_common_odds(tables):
    n, a_count, b_count, joint = tables[["n", "a", "b", "joint"]].to_numpy(dtype=float).T
    a, b = a_count / n, b_count / n
    outcomes = np.column_stack([joint, a_count - joint, b_count - joint, n - a_count - b_count + joint])
    patients = tables.groupby("patient")["n"].transform("sum").to_numpy()[:, None]
    weights = outcomes / patients

    def loss(log_odds):
        overlap = joint_probability(a, b, log_odds)
        cells = np.column_stack([overlap, a - overlap, b - overlap, 1 - a - b + overlap])
        return float(-np.sum(weights * np.log(np.clip(cells, 1e-14, 1))))

    result = minimize_scalar(loss, bounds=(-12, 12), method="bounded")
    if not result.success or not np.isfinite(result.fun):
        raise RuntimeError("Common odds-ratio fit failed")
    return float(result.x)


def product(frame):
    return (frame["a"] / frame["n"]) * (frame["b"] / frame["n"])


def features(tables):
    fields = tables.groupby("fov")[["n", "a", "b"]].sum()
    patients = tables.groupby("patient")[["n", "a", "b"]].sum()
    n, a, b = tables[["n", "a", "b"]].to_numpy(dtype=float).T
    tile_lo, tile_hi = bounds(a / n, b / n)
    frame = pd.DataFrame(index=patients.index)
    frame["a"] = patients["a"] / patients["n"]
    frame["b"] = patients["b"] / patients["n"]
    frame["patient_independence"] = product(patients)
    frame["field_independence"] = (
        fields["n"] * product(fields)
    ).groupby(tables.drop_duplicates("fov").set_index("fov")["patient"]).sum() / patients["n"]
    frame["tile_independence"] = (tables["n"] * product(tables)).groupby(tables["patient"]).sum() / patients["n"]
    frame["tile_midpoint"] = (
        tables["n"] * (tile_lo + tile_hi) / 2
    ).groupby(tables["patient"]).sum() / patients["n"]
    return frame


def predictions(train, target):
    train_features = features(train)
    target_features = features(target)
    point = target_features[list(POINT_COMPARATORS[:4])].copy()
    train_patients = train.groupby("patient")[["n", "a", "b", "joint"]].sum().reset_index()
    patient_or = fit_common_odds(train_patients)
    a, b = target_features[["a", "b"]].to_numpy().T
    point["patient_common_odds"] = joint_probability(a, b, patient_or)

    tile_n = target["n"].to_numpy(dtype=float)
    tile_a, tile_b = target[["a", "b"]].to_numpy(dtype=float).T / tile_n
    target_patients = target.groupby("patient")["n"].sum()
    tile_or = fit_common_odds(train)
    point["tile_common_odds"] = (
        target["n"] * joint_probability(tile_a, tile_b, tile_or)
    ).groupby(target["patient"]).sum() / target_patients

    x = train["a"].to_numpy() / train["n"].to_numpy()
    y = train["b"].to_numpy() / train["n"].to_numpy()
    w = np.sqrt(train["n"].to_numpy() / train.groupby("patient")["n"].transform("sum").to_numpy())
    design = np.column_stack([1 - x, x])
    ecology, *_ = np.linalg.lstsq(w[:, None] * design, w * y, rcond=None)
    tile_lo, tile_hi = bounds(tile_a, tile_b)
    point["ecological_regression"] = (
        target["n"] * np.clip(tile_a * ecology[1], tile_lo, tile_hi)
    ).groupby(target["patient"]).sum() / target_patients

    scaler = StandardScaler().fit(train_features)
    ridge = Ridge(alpha=1.0).fit(scaler.transform(train_features), truth(train))
    lower, upper = bounds(a, b)
    point["bounded_ridge"] = np.clip(ridge.predict(scaler.transform(target_features)), lower, upper)
    if point.isna().any().any() or list(point.columns) != list(POINT_COMPARATORS):
        raise ValueError("Missing development predictions")
    return point


def truth(tables):
    patients = tables.groupby("patient")[["n", "joint"]].sum()
    return patients["joint"] / patients["n"]


def errors_for_dev(tables):
    errors = []
    for patient in sorted(tables["patient"].unique()):
        held = tables["patient"].eq(patient)
        target = tables.loc[held]
        point = predictions(tables.loc[~held], target.drop(columns="joint"))
        errors.append(point.sub(truth(target), axis=0).abs())
    return pd.concat(errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    tables = development_tables()
    errors = errors_for_dev(tables)
    mae = errors.mean()
    report = {
        "stage": "development baseline screen",
        "test_scores_computed": False,
        "development_patient_count": len(errors),
        "development_field_count": int(tables["fov"].nunique()),
        "development_tile_count": len(tables),
        "baseline_patient_mae": mae.to_dict(),
        "best_baseline": str(mae.idxmin()),
        "best_baseline_mae": float(mae.min()),
        "saturation_threshold": 0.02,
        "stop_for_saturation": bool(mae.min() < 0.02),
        "weakest_point": (
            "The same MIBI acquisition supplies marginals and truth. Development sample "
            "is small and dominated by one site. The public archive shares physical row "
            "groups; extraction retains only development outcomes for scoring."
        ),
    }
    BASELINES.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()