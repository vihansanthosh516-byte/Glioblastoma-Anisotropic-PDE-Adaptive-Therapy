"""Track C loop 4: build the patient-level exposure/covariate frame from the pre-lock caches.

Reads only data/trackC_cdkn2a/* (written by trackC_cdkn2a_fetch.py) and the allowlisted clinical
columns. No outcome value is read here. Outcomes are joined only by trackC_cdkn2a_analysis.py after
the lock gate passes.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

import trackC_cdkn2a_common as C

GENE = "CDKN2A"
CN_CALLERS = {"ascat3": "ASCAT3", "ascat2": "ASCAT2", "absolute": "ABSOLUTE LiftOver"}
MGMT_MAP = {"METHYLATED": 1.0, "UNMETHYLATED": 0.0}


def cache_paths(cache: Path = C.CACHE) -> dict:
    cache = Path(cache)
    return {
        "manifest": cache / "manifest.json",
        "idh": cache / "idh_cbioportal.json",
        "star": cache / "star_primary_cases.json",
        "gistic": cache / "gistic_cdkn2a.csv",
        "mgmt": cache / "mgmt_cbioportal.csv",
        **{f"cn_{k}": cache / f"cn_gene_level_{k}.csv" for k in CN_CALLERS},
    }


def gene_level_labels(cn: pd.DataFrame, caller: str) -> pd.DataFrame:
    """cn rows: pid, sample_barcode, gene_name, copy_number, min_copy_number. One label per patient
    (primary tumour aliquot, smallest barcode). Also returns the descriptive copy_number==0 label and how
    many patients had more than one primary-tumour file and whether their labels conflicted."""
    g = cn[cn["gene_name"] == GENE].copy()
    if g.empty:
        return pd.DataFrame(columns=["pid", f"lab_{caller}", f"lab_{caller}_cn0", f"n_files_{caller}",
                                     f"conflict_{caller}"])
    g["lab"] = g["min_copy_number"].map(C.label_gene_level_cn)
    g["lab_cn0"] = g["copy_number"].map(C.label_gene_level_cn)
    prim = g[g["sample_barcode"].str[13:15] == "01"]
    nfiles = prim.groupby("pid")["lab"].agg(["size", "nunique"])
    chosen = C.choose_primary_aliquot(prim)
    out = chosen[["pid", "lab", "lab_cn0"]].rename(columns={"lab": f"lab_{caller}", "lab_cn0": f"lab_{caller}_cn0"})
    out[f"n_files_{caller}"] = out["pid"].map(nfiles["size"]).astype(int)
    out[f"conflict_{caller}"] = out["pid"].map(nfiles["nunique"] > 1)
    return out.reset_index(drop=True)


def gistic_labels(gi: pd.DataFrame) -> pd.DataFrame:
    g = gi[gi["sample_barcode"].str[13:15] == "01"].copy()
    g["lab_gistic"] = g["value"].map(C.label_gistic)
    return C.choose_primary_aliquot(g)[["pid", "lab_gistic"]].reset_index(drop=True)


def mgmt_values(mg: pd.DataFrame) -> pd.DataFrame:
    v = mg.copy()
    v["mgmt"] = v["mgmt_raw"].fillna("").str.strip().str.upper().map(MGMT_MAP)
    # several sources/attributes per patient: keep only unanimous non-missing calls
    agg = v.dropna(subset=["mgmt"]).groupby("pid")["mgmt"].agg(["nunique", "first"])
    out = pd.DataFrame({"pid": agg.index, "mgmt": np.where(agg["nunique"] == 1, agg["first"], np.nan)})
    return out.reset_index(drop=True)


def build_frame(cache: Path = C.CACHE, clinical_csv: Path = C.CLINICAL_CSV) -> pd.DataFrame:
    """All TCGA-GBM patients in the clinical CSV with flags and labels. No outcomes."""
    p = cache_paths(cache)
    clin = C.load_clinical_covariates(clinical_csv)
    df = C.parse_covariates(clin)
    idh = json.loads(p["idh"].read_text())
    seq = set(idh["sequenced_patients"])
    mut = set(idh["idh_mutant_patients"])
    df["sequenced"] = df["pid"].isin(seq)
    df["idh_wt"] = df["sequenced"] & ~df["pid"].isin(mut)
    for k in CN_CALLERS:
        path = p[f"cn_{k}"]
        if path.exists():
            cn = pd.read_csv(path, dtype={"pid": str, "sample_barcode": str, "gene_name": str})
            df = df.merge(gene_level_labels(cn, k), on="pid", how="left")
        else:
            df[f"lab_{k}"] = np.nan
    if p["gistic"].exists():
        df = df.merge(gistic_labels(pd.read_csv(p["gistic"], dtype={"pid": str, "sample_barcode": str})),
                      on="pid", how="left")
    else:
        df["lab_gistic"] = np.nan
    if p["mgmt"].exists():
        df = df.merge(mgmt_values(pd.read_csv(p["mgmt"], dtype=str)), on="pid", how="left")
    else:
        df["mgmt"] = np.nan
    star = set(json.loads(p["star"].read_text())["cases"]) if p["star"].exists() else set()
    df["rna_star"] = df["pid"].isin(star)
    return df


def main_cohort_mask(df: pd.DataFrame) -> pd.Series:
    """Plan s1 population before landmark: IDH-wt, diagnosed >= 2005, RT and TMZ recorded, ASCAT3 label."""
    return (df["idh_wt"] & (df["year"] >= C.DIAG_YEAR_MIN) & df["rt"] & df["tmz"]
            & df["lab_ascat3"].notna())


def all_comers_mask(df: pd.DataFrame) -> pd.Series:
    """Selection-sensitivity estimand (a): IDH-wt, diagnosed >= 2005, ASCAT3 label, no treatment restriction."""
    return df["idh_wt"] & (df["year"] >= C.DIAG_YEAR_MIN) & df["lab_ascat3"].notna()
