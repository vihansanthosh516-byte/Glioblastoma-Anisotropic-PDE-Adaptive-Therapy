"""Track C loop 4 -> integration (D9): per-patient TCGA covariate block for the strict cohort. NO outcomes.

Strict cohort = plan s1 population before landmark (IDH-wt, diagnosed >= 2005, RT and TMZ recorded,
ASCAT3 CDKN2A label available; F2 n = 143). For each patient: CDKN2A label under ASCAT3, ASCAT2,
ABSOLUTE (and GISTIC2), age, MGMT, KPS, IDH call, purity, and missingness flags.

Sources: pre-lock caches from trackC_cdkn2a_fetch.py (labels, IDH, MGMT), allowlisted clinical columns
(age, KPS), and ABSOLUTE purity from data/external/trackA_tcga_purity/absolute.txt (PanCanAtlas ABSOLUTE
purity table already on disk; only columns 'array' and 'purity' are read). ASCAT purity is not fetched
by this build and is exported as null with its flag set.
Writes output/trackC_covariates_for_integration_<date>.json; refuses to overwrite.
Usage: python -W ignore src/trackC_cdkn2a_export_covariates.py
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import trackC_cdkn2a_cohort as K
import trackC_cdkn2a_common as C

PURITY_ABSOLUTE = C.ROOT / "data" / "external" / "trackA_tcga_purity" / "absolute.txt"
EXPORT_CALLERS = ("ascat3", "ascat2", "absolute", "gistic")

SCHEMA = {
    "pid": "TCGA patient barcode (12 characters)",
    "tss": "tissue source site code from the barcode",
    "idh_call": "'wildtype' (sequenced in cBioPortal PanCan, no non-silent IDH1/2 mutation); strict cohort is all wildtype",
    "cdkn2a": "object caller -> 1 (homozygous deletion), 0 (not), null (no call). ascat3/ascat2/absolute: GDC gene-level "
              "min_copy_number == 0; gistic: GISTIC2 thresholded == -2",
    "age_years": "age_at_diagnosis (years), null if missing",
    "mgmt_methylated": "1 methylated, 0 unmethylated, null missing or conflicting sources (cBioPortal MGMT attributes)",
    "kps": "karnofsky_performance_status as recorded (number), null if missing",
    "kps_ge_80": "1 if KPS >= 80, 0 if < 80, null if missing",
    "purity_absolute": "PanCanAtlas ABSOLUTE purity of the primary-tumour (-01) sample, null if absent",
    "purity_ascat": "always null in this export (ASCAT purity not fetched)",
    "rna_star_available": "GDC STAR-Counts primary-tumour file exists for the case",
    "missing": "object of booleans: true = value missing for that field",
}


def load_absolute_purity(path: Path = PURITY_ABSOLUTE) -> pd.DataFrame:
    p = pd.read_csv(path, sep="\t", dtype=str, usecols=["array", "purity"])
    C.assert_no_outcome_columns(p.columns)
    p = p[p["array"].str[13:15] == "01"].copy()
    p["pid"] = p["array"].str[:12]
    p["purity_absolute"] = pd.to_numeric(p["purity"], errors="coerce")
    # duplicate primary arrays per patient: keep the smallest array id (deterministic)
    return p.sort_values("array").groupby("pid", sort=True).head(1)[["pid", "purity_absolute"]]


def _num(v):
    return None if v is None or (isinstance(v, float) and np.isnan(v)) or pd.isna(v) else float(v)


def build_export(df: pd.DataFrame, purity: pd.DataFrame, kps_raw: pd.Series) -> list:
    d = df.copy()
    for c in EXPORT_CALLERS:
        if f"lab_{c}" not in d:
            d[f"lab_{c}"] = np.nan
    strict = d[K.main_cohort_mask(d)].merge(purity, on="pid", how="left")
    strict["kps"] = strict["pid"].map(kps_raw)
    rows = []
    for _, r in strict.sort_values("pid").iterrows():
        rec = {"pid": r["pid"], "tss": r["tss"], "idh_call": "wildtype",
               "cdkn2a": {c: _num(r[f"lab_{c}"]) for c in EXPORT_CALLERS},
               "age_years": _num(r["age"]), "mgmt_methylated": _num(r["mgmt"]), "kps": _num(r["kps"]),
               "kps_ge_80": _num(r["kps80"]), "purity_absolute": _num(r.get("purity_absolute")),
               "purity_ascat": None, "rna_star_available": bool(r["rna_star"])}
        rec["missing"] = {**{f"cdkn2a_{c}": rec["cdkn2a"][c] is None for c in EXPORT_CALLERS},
                          "age": rec["age_years"] is None, "mgmt": rec["mgmt_methylated"] is None,
                          "kps": rec["kps"] is None, "purity_absolute": rec["purity_absolute"] is None,
                          "purity_ascat": True}
        rows.append(rec)
    return rows


def missing_summary(rows: list) -> dict:
    keys = rows[0]["missing"].keys() if rows else []
    return {k: int(sum(r["missing"][k] for r in rows)) for k in keys}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", type=Path, default=C.CACHE)
    ap.add_argument("--clinical", type=Path, default=C.CLINICAL_CSV)
    ap.add_argument("--purity", type=Path, default=PURITY_ABSOLUTE)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    p = K.cache_paths(a.cache)
    absent = [k for k in ("idh", "cn_ascat3") if not p[k].exists()]
    if absent:
        raise SystemExit(f"missing caches {absent}; run src/trackC_cdkn2a_fetch.py first "
                         "(the strict cohort needs IDH calls and ASCAT3 availability)")
    date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    out = a.out or C.OUTPUT / f"trackC_covariates_for_integration_{date}.json"
    if out.exists():
        raise C.OverwriteRefusedError(f"refusing to overwrite {out}")
    df = K.build_frame(a.cache, a.clinical)
    clin = C.load_clinical_covariates(a.clinical)
    kps_raw = pd.Series(pd.to_numeric(clin["karnofsky_performance_status"], errors="coerce").values,
                        index=clin["pid"])
    rows = build_export(df, load_absolute_purity(a.purity), kps_raw)
    inputs = {k: {"path": str(v), "sha256": C.sha256_file(v)} for k, v in p.items() if v.exists()}
    inputs["clinical_csv"] = {"path": str(a.clinical), "sha256": C.sha256_file(a.clinical),
                              "columns_read": list(C.ALLOWED_CLINICAL_COLUMNS)}
    inputs["purity_absolute"] = {"path": str(a.purity), "sha256": C.sha256_file(a.purity),
                                 "columns_read": ["array", "purity"]}
    obj = {"plan": "paper/trackC_plan_loop4_2026-12-13.md", "purpose": "integration covariate block (D9)",
           "outcomes_read": False, "created_utc": datetime.now(timezone.utc).isoformat(),
           "cohort": "strict: IDH-wt, year_of_diagnosis >= 2005, radiation_any TRUE, chemo_tmz TRUE, ASCAT3 label",
           "n": len(rows), "f2_reported_n": 143, "schema": SCHEMA, "missing_counts": missing_summary(rows),
           "inputs": inputs, "patients": rows}
    C.write_json_new(out, C.clean_for_json(obj))
    print(f"wrote {out}: n = {len(rows)}; missing {obj['missing_counts']}")


if __name__ == "__main__":
    main()
