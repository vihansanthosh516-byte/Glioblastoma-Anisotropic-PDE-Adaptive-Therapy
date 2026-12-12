"""Evaluate the preregistered two-stage FFPE RNA model on development folds."""

import json

import numpy as np
from sklearn.preprocessing import StandardScaler

from trackA_ffpe_baselines import (
    OUTPUT, RNA, baseline_predictions, development_errors, eligible_ids,
    label_indices, logistic, module_features, read_columns, reference_labels,
)
from trackA_ffpe_raw_dev import REPORT as BASELINE_REPORT, preprocessor, specimen_files

REPORT = OUTPUT / "trackA_ffpe_dev_candidate_2026-12-11.json"
MARGIN = 0.02


def conditional_model(train, labels, test):
    modules_train = module_features(train)
    modules_test = module_features(test)
    scaler = StandardScaler().fit(modules_train)
    x_train = scaler.transform(modules_train)
    x_test = scaler.transform(modules_test)
    class_ids = label_indices(labels)
    rt = class_ids != 0
    p_rtk = logistic().fit(x_train, rt).predict_proba(x_test)[:, 1]
    p_ii_given_rtk = logistic().fit(x_train[rt], class_ids[rt] == 2).predict_proba(x_test)[:, 1]
    return {
        "two_stage_module_l2": np.column_stack((
            1 - p_rtk, p_rtk * (1 - p_ii_given_rtk), p_rtk * p_ii_given_rtk
        ))
    }


def main():
    baseline_summary = json.loads(BASELINE_REPORT.read_text(encoding="utf-8"))
    if not baseline_summary["development_eligible"] or baseline_summary["stop_for_saturation"]:
        raise RuntimeError("A14 did not clear the eligibility and baseline gates")
    patients = eligible_ids()[:36]
    beta = preprocessor(None, specimen_files(patients)).loc[:, patients]
    labels, _ = reference_labels(beta)
    rna = read_columns(RNA, patients).T
    labels = labels.loc[labels.index.isin(rna.index[(rna.fillna(0) > 0).any(axis=1)])]
    rna = rna.loc[labels.index]
    baseline_errors = development_errors(rna, labels, baseline_predictions)
    if not np.allclose(
        list(baseline_summary["baseline_brier_sum"].values()), baseline_errors.mean().to_numpy()
    ):
        raise RuntimeError("Existing baseline results were not reproduced")
    candidate = development_errors(rna, labels, conditional_model).iloc[:, 0]
    gains = baseline_errors.sub(candidate, axis=0)
    beats = (gains > MARGIN).sum()
    passes = bool((gains.mean() >= MARGIN).all() and (beats > len(labels) / 2).all())
    report = {
        "stage": "development candidate screen",
        "development_patient_count": len(labels),
        "test_assay_columns_projected": False,
        "candidate_brier_sum": float(candidate.mean()),
        "baseline_brier_sum": baseline_errors.mean().to_dict(),
        "mean_improvement_vs_each_baseline": gains.mean().to_dict(),
        "patients_improving_over_margin": beats.to_dict(),
        "advance_to_test_lock": passes,
        "weakest_point": (
            "Single archival cohort and one fixed DNA reference classifier. "
            "Development performance cannot establish assay transport."
        ),
    }
    REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()