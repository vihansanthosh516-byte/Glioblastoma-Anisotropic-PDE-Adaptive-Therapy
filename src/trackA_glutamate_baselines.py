"""Run preregistered A19 baselines on the discovery cohort only."""

import contextlib
import csv
import gzip
import hashlib
import io
import json
import shutil
import subprocess
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import rankdata
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Lasso, LinearRegression, Ridge
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler

from trackA_glutamate_metadata import (
    STUDIES, feature_inventory, public_archive, rna_metadata, sample_metadata,
)

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output"
METADATA = OUTPUT / "trackA_glutamate_metadata_2026-12-11.json"
RNA_CACHE = OUTPUT / "trackA_glutamate_rna_dev_cache"
UNITEDMET = OUTPUT / "trackA_unitedmet_code"
REPORT = OUTPUT / "trackA_glutamate_dev_baselines_2026-12-11.json"
UNITEDMET_COMMIT = "a9a5a5c3d8980eab90843d47d3e7d32948e319fc"
SEED = 20261211
MODULES = {
    "glutaminase": ("GLS", "GLS2"), "synthase": ("GLUL",),
    "transamination": ("GOT1", "GOT2", "GPT2"),
    "import": ("SLC1A5", "SLC38A1", "SLC38A2"),
    "uptake": ("SLC1A2", "SLC1A3"), "cystine_exchange": ("SLC7A11", "SLC3A2"),
    "neuronal": ("RBFOX3", "SNAP25", "SYT1"), "myeloid": ("PTPRC", "LST1", "TYROBP"),
}
MARKERS = sorted(set().union(*map(set, MODULES.values())))


def discovery_files():
    source = public_archive()
    metadata = json.loads(METADATA.read_text(encoding="utf-8"))
    with source.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != metadata["supplement_sha256"]:
            raise ValueError("CPTAC public archive differs from preregistration")
    member, columns, features = feature_inventory(source)
    if features != {"L-glutamic acid": 1, "L-glutamine": 1}:
        raise ValueError("Unexpected duplicated or missing metabolite identifiers")
    discovery = sample_metadata(STUDIES["discovery"])
    confirmatory = sample_metadata(STUDIES["confirmatory"])
    keep = (set(discovery) & columns) - set(confirmatory)
    rna = rna_metadata(keep)
    files = {}
    for case in sorted(keep):
        hits = set().union(*(rna.get((case, s.strip()), set()) for s in discovery[case].split(",")))
        if len(hits) == 1:
            files[case] = hits.pop()
    if len(files) != metadata["counts"]["discovery"]["one_rna_file_from_case_sample_metadata"]:
        raise ValueError("Discovery paired inventory changed")
    return source, member, files


def read_target(source, member, cases):
    def value(text):
        if text.strip().lower() in {"", "na", "nan", "null"}:
            return np.nan
        return float(text)

    with zipfile.ZipFile(source) as zf:
        with io.TextIOWrapper(gzip.GzipFile(fileobj=zf.open(member)), encoding="latin-1") as stream:
            rows = csv.reader(stream, delimiter="\t")
            header = next(rows)
            indices = [header.index(case) for case in cases]
            selected = {
                row[0]: [value(row[i]) for i in indices]
                for row in rows if row[0] in ("L-glutamic acid", "L-glutamine")
            }
    counts = {name: int(np.isfinite(outcome).sum()) for name, outcome in selected.items()}
    target = pd.Series(
        np.array(selected["L-glutamic acid"]) - np.array(selected["L-glutamine"]),
        index=cases, name="gc_ms_glutamate_glutamine_log_contrast",
    ).replace([np.inf, -np.inf], np.nan).dropna()
    return target, counts


def read_rna(item):
    case, file_id = item
    path = RNA_CACHE / (file_id + ".tsv")
    if not path.exists():
        url = "https://api.gdc.cancer.gov/data/" + file_id
        temporary = path.with_suffix(".partial")
        for attempt in range(3):
            try:
                with urlopen(url, timeout=30) as response, temporary.open("wb") as stream:
                    shutil.copyfileobj(response, stream)
                temporary.replace(path)
                break
            except (OSError, TimeoutError):
                if attempt == 2:
                    raise
    assay = pd.read_csv(path, sep="\t", comment="#", usecols=["gene_id", "gene_name", "tpm_unstranded"])
    assay = assay.loc[assay["gene_id"].str.startswith("ENSG", na=False)]
    tpm = assay.groupby("gene_name")["tpm_unstranded"].sum(min_count=1)
    if (tpm < 0).any():
        raise ValueError("Unexpected negative TPM")
    return np.log1p(tpm).rename(case)


def discovery_tables():
    source, member, files = discovery_files()
    target, feature_counts = read_target(source, member, list(files))
    RNA_CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=8) as executor:
        rna = pd.DataFrame(list(executor.map(read_rna, [(case, files[case]) for case in target.index])))
    eligible = np.isfinite(rna.reindex(columns=MARKERS)).all(axis=1)
    counts = {
        "matched_open_metadata": len(files),
        "finite_single_metabolite": feature_counts,
        "finite_paired_metabolites": len(target),
        "usable_rna_modules": int(eligible.sum()),
    }
    return rna.loc[eligible], target.loc[rna.index[eligible]], counts


def prepare_modules(train, target):
    scaler = StandardScaler().fit(train[MARKERS])

    def convert(data):
        z = pd.DataFrame(scaler.transform(data[MARKERS]), columns=MARKERS, index=data.index)
        return pd.DataFrame({key: z[list(genes)].mean(axis=1) for key, genes in MODULES.items()})

    return convert(train), convert(target)


def select_genes(train, limit):
    complete = train.columns[train.notna().all()]
    variance = train[complete].var()
    return sorted(complete, key=lambda gene: (-variance[gene], gene))[:limit]


def rank_quantiles(ranks, target):
    return np.quantile(target, np.clip(ranks, 0, 1))


def mirth(train, y, target):
    # MIRTH uses within-batch rank harmonization and observed-entry L-BFGS-B NMF.
    train_frame = np.column_stack([y, train])
    target_frame = np.column_stack([np.full(len(target), np.nan), target])
    ranks = np.concatenate([
        rankdata(train_frame, axis=0, method="average", nan_policy="omit") / (len(train_frame) + 1),
        rankdata(target_frame, axis=0, method="average", nan_policy="omit") / (len(target_frame) + 1),
    ])
    observed = np.isfinite(ranks)
    values = np.nan_to_num(ranks)
    n, m = values.shape
    k = 30
    start = np.random.default_rng(42).random(n * k + k * m)

    def factors(vector):
        return vector[:n * k].reshape(n, k), vector[n * k:].reshape(k, m)

    def objective(vector):
        w, h = factors(vector)
        residual = (w @ h - values) * observed
        grad = np.concatenate([(2 * residual @ h.T).ravel(), (2 * w.T @ residual).ravel()])
        return float(np.square(residual).sum()), grad

    fit = minimize(objective, start, jac=True, bounds=[(0, None)] * len(start), method="L-BFGS-B")
    if not np.isfinite(fit.fun) or not fit.success:
        raise RuntimeError(f"MIRTH optimizer failed: {fit.message}")
    w, h = factors(fit.x)
    return rank_quantiles((w @ h)[len(train):, 0], y)


def unitedmet(train, y, target):
    from UnitedMet.impute_met.pyro_model import (
        generate_pyro_data, posterior_prediction_3D, run_pyro_svi,
    )
    import torch

    torch.set_num_threads(1)
    samples = np.concatenate([
        np.column_stack([y, train]),
        np.column_stack([np.full(len(target), np.nan), target]),
    ])
    cut = len(train)
    batches = np.repeat([0, 1], [cut, len(target)])
    data = generate_pyro_data(samples, 10, 2, batches)
    n, j, k, counts, order, _, _ = data
    starts, stops = [0, cut], [cut, len(samples)]
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        w, w_sd, h, h_sd, _ = run_pyro_svi(n, j, k, 2, starts, stops, counts, order, 2000)
    generator = np.random.default_rng(SEED)
    sample_w = generator.normal(w, w_sd, size=(1000, *w.shape))
    sample_h = generator.normal(h[:, :1], h_sd[:, :1], size=(1000, h.shape[0], 1))
    ranks = posterior_prediction_3D(sample_w @ sample_h, 2, starts, stops)[:, cut:, 0]
    q = 1 - (ranks.mean(axis=0) + 0.5) / len(target)
    return rank_quantiles(q, y)


def baseline_predictions(train, y, target):
    result = {"median": np.full(len(target), np.median(y))}
    correlated = train[MARKERS].corrwith(pd.Series(y, index=train.index)).abs().fillna(0)
    marker = max(MARKERS, key=correlated.__getitem__)
    result["best_single_gene"] = LinearRegression().fit(train[[marker]], y).predict(target[[marker]])
    contrast_train = (train["GLS"] - train["GLUL"]).to_numpy().reshape(-1, 1)
    contrast_test = (target["GLS"] - target["GLUL"]).to_numpy().reshape(-1, 1)
    result["gls_minus_glul"] = LinearRegression().fit(contrast_train, y).predict(contrast_test)
    modules_train, modules_target = prepare_modules(train, target)
    result["flat_modules"] = Ridge(alpha=1).fit(modules_train, y).predict(modules_target)

    genes = select_genes(train, 256)
    x_train, x_target = train[genes], target[genes].fillna(train[genes].median())
    scaler = StandardScaler().fit(x_train)
    scaled_train, scaled_target = scaler.transform(x_train), scaler.transform(x_target)
    result["lasso"] = Lasso(alpha=0.05, max_iter=5000).fit(scaled_train, y).predict(scaled_target)
    result["forest"] = RandomForestRegressor(
        n_estimators=300, min_samples_leaf=4, random_state=SEED, n_jobs=2
    ).fit(x_train, y).predict(x_target)
    result["unitedmet"] = unitedmet(x_train.to_numpy(), y, x_target.to_numpy())
    result["mirth"] = mirth(x_train.to_numpy(), y, x_target.to_numpy())
    return result


def development_errors(rna, target, predict):
    partition = KFold(n_splits=5, shuffle=True, random_state=SEED)
    records = []
    for train, held_out in partition.split(rna):
        y_train = target.iloc[train].to_numpy()
        origin, scale = y_train.mean(), y_train.std(ddof=1)
        if not np.isfinite(scale) or scale == 0:
            raise ValueError("Discovery outcome scale is unusable")
        y_test = (target.iloc[held_out].to_numpy() - origin) / scale
        score = predict(rna.iloc[train], (y_train - origin) / scale, rna.iloc[held_out])
        records.append(pd.DataFrame(
            {name: np.abs(values - y_test) for name, values in score.items()},
            index=rna.index[held_out],
        ))
    errors = pd.concat(records).loc[rna.index]
    if not np.isfinite(errors.to_numpy()).all():
        raise ValueError("Nonfinite comparator scores")
    return errors


def configure_unitedmet():
    if not UNITEDMET.exists():
        subprocess.run(
            ["git", "clone", "--quiet", "https://github.com/reznik-lab/UnitedMet.git", str(UNITEDMET)],
            check=True,
        )
        subprocess.run(["git", "-C", str(UNITEDMET), "checkout", "--quiet", UNITEDMET_COMMIT], check=True)
    commit = subprocess.check_output(["git", "-C", str(UNITEDMET), "rev-parse", "HEAD"], text=True).strip()
    if commit != UNITEDMET_COMMIT:
        raise ValueError("Unexpected UnitedMet code revision")
    sys.path.insert(0, str(UNITEDMET))


def main():
    configure_unitedmet()
    rna, target, qc = discovery_tables()
    report = {
        "stage": "development baseline screen",
        "discovery_patient_count": len(target),
        "outcome_and_rna_qc": qc,
        "test_metabolite_values_parsed": False,
        "development_eligible": len(target) >= 35,
        "weakest_point": "Discovery and confirmatory patients are disjoint but share upstream public GC-MS batch processing.",
    }
    if report["development_eligible"]:
        losses = development_errors(rna, target, baseline_predictions).mean()
        report.update({
            "baseline_mae_discovery_sd": losses.to_dict(),
            "best_baseline": str(losses.idxmin()),
            "best_baseline_mae": float(losses.min()),
            "stop_for_saturation": bool(losses.min() < 0.20),
        })
    REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()