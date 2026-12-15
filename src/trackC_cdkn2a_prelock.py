"""Track C loop 4, pre-lock items 1-4 and the C0 concordance study (plan section 5). No outcomes.

Reads the caches from trackC_cdkn2a_fetch.py and the allowlisted clinical columns, then writes
output/trackC_prelock_counts_<date>.json (refuses to overwrite):
 1. ASCAT3 zero-copy prevalence in the main cohort (plan s1; F2 reported n = 143)
 2. |S_a| for ABSOLUTE and GISTIC; overlap with the STAR RNA subset
 3. ASCAT3 vs ABSOLUTE and ASCAT3 vs GISTIC 2x2 tables, kappa, discordant n  (= C0, always reported)
 4. MGMT, KPS, TSS coverage; TSS clusters after merging sites < 3; complete-case n; KPS-drop rule
 + feasibility stop (|S_a| < 100 for both alternative labels -> C1 dropped)
Item 5 (total post-landmark events) is outcome access and lives in trackC_cdkn2a_prelock_events.py.
"""
from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import trackC_cdkn2a_cohort as K
import trackC_cdkn2a_common as C


def coverage(s: pd.Series) -> dict:
    return {"n": int(len(s)), "available": int(s.notna().sum()), "missing": int(s.isna().sum()),
            "missing_fraction": float(s.isna().mean()) if len(s) else None}


def c0_block(df: pd.DataFrame) -> dict:
    out = {}
    for a in C.ALT_CALLERS + C.EXTRA_CALLERS:
        out[f"ascat3_vs_{a}"] = C.agreement_metrics(C.table_from_labels(df["lab_ascat3"], df[f"lab_{a}"]))
    out["absolute_vs_gistic"] = C.agreement_metrics(C.table_from_labels(df["lab_absolute"], df["lab_gistic"]))
    if "lab_ascat3_cn0" in df:
        out["ascat3_min_cn0_vs_copy_number0"] = C.agreement_metrics(
            C.table_from_labels(df["lab_ascat3"], df["lab_ascat3_cn0"]))
    labs = df[["lab_ascat3", "lab_absolute", "lab_gistic"]]
    full = labs.dropna()
    patt = full.astype(int).astype(str).agg("".join, axis=1).value_counts()
    out["three_caller_patterns"] = {"n_all_three": int(len(full)),
                                    "pattern_key": "ascat3,absolute,gistic (1 = deleted)",
                                    "counts": {k: int(v) for k, v in patt.sort_index().items()},
                                    "unanimous": int(((full.sum(1) == 0) | (full.sum(1) == 3)).sum())}
    return out


def build_counts(df: pd.DataFrame, f2_n: int = 143) -> dict:
    df = df.copy()
    for c in C.CALLERS + C.EXTRA_CALLERS:          # an optional caller cache may be absent
        if f"lab_{c}" not in df:
            df[f"lab_{c}"] = np.nan
    main = df[K.main_cohort_mask(df)].copy()
    allc = df[K.all_comers_mask(df)].copy()
    res = {"cohort": {
        "definition": "IDH-wt (cBioPortal PanCan sequenced, no non-silent IDH1/2), year_of_diagnosis >= 2005, "
                      "radiation_any TRUE, chemo_tmz TRUE, ASCAT3 CDKN2A label available",
        "n_main": int(len(main)), "f2_reported_n": f2_n, "matches_f2": int(len(main)) == f2_n,
        "n_all_comers_sensitivity_a": int(len(allc)),
        "n_ascat3_multi_file_patients": int((main.get("n_files_ascat3", pd.Series(dtype=float)) > 1).sum()),
        "n_ascat3_multi_file_conflicts": int(main.get("conflict_ascat3", pd.Series(dtype=bool)).fillna(False).sum()),
    }}
    pos = main["lab_ascat3"]
    res["item1_ascat3_prevalence"] = {"n": int(pos.notna().sum()), "deleted": int((pos == 1).sum()),
                                      "prevalence": float(pos.mean()), "planning_placeholder": 0.57}
    if "lab_ascat3_cn0" in main:
        res["item1_ascat3_prevalence"]["descriptive_copy_number_eq_0_rule"] = {
            "deleted": int((main["lab_ascat3_cn0"] == 1).sum()), "n": int(main["lab_ascat3_cn0"].notna().sum())}
    rna = main["rna_star"]
    sa = {}
    for a in C.ALT_CALLERS + C.EXTRA_CALLERS:
        has = main[f"lab_{a}"].notna()
        sa[a] = {"S_a": int(has.sum()), "S_a_with_star_rna": int((has & rna).sum()),
                 "plan_label": a in C.ALT_CALLERS}
    sa["star_rna_in_main"] = int(rna.sum())
    sa["f2_reported_star_rna_n"] = 108
    res["item2_label_coverage"] = sa
    res["c0_agreement_main_cohort"] = c0_block(main)
    res["c0_agreement_all_comers"] = c0_block(allc)
    kmiss = float(main["kps80"].isna().mean())
    cc_cols = ["age", "mgmt"] + (["kps80"] if kmiss <= C.KPS_MAX_MISSING else [])
    res["item4_covariates"] = {
        "age": coverage(main["age"]), "mgmt": coverage(main["mgmt"]), "kps80": coverage(main["kps80"]),
        "mgmt_methylated": int((main["mgmt"] == 1).sum()),
        "kps_dropped_rule_gt_0.40_missing": kmiss > C.KPS_MAX_MISSING,
        "model_covariates": cc_cols,
        "complete_case_n": int(main[cc_cols].notna().all(1).sum()),
        "tss": C.cluster_summary(main["tss"]),
    }
    feas = {a: res["item2_label_coverage"][a]["S_a"] for a in C.ALT_CALLERS}
    res["feasibility_stop"] = {"S_a": feas, "threshold": C.FEASIBILITY_MIN_SA,
                               "c1_dropped": all(v < C.FEASIBILITY_MIN_SA for v in feas.values())}
    res["item5"] = ("NOT RUN HERE: total post-landmark events are outcome access (plan s5 item 5, 'limited outcome "
                    "access'); see src/trackC_cdkn2a_prelock_events.py, which needs the user's explicit flag.")
    res["rna_label"] = ("not computed: plan s4 defers the RNA low-expression rule to Track A's locked rule, "
                        "which was not found; only STAR availability is counted")
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", type=Path, default=C.CACHE)
    ap.add_argument("--clinical", type=Path, default=C.CLINICAL_CSV)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    p = K.cache_paths(a.cache)
    need = ["idh", "cn_ascat3", "cn_absolute", "gistic", "mgmt", "star"]
    absent = [k for k in need if not p[k].exists()]
    if absent:
        raise SystemExit(f"missing caches {absent}; run src/trackC_cdkn2a_fetch.py first")
    df = K.build_frame(a.cache, a.clinical)
    res = build_counts(df)
    inputs = {k: {"path": str(v), "sha256": C.sha256_file(v)} for k, v in p.items() if v.exists()}
    inputs["clinical_csv"] = {"path": str(a.clinical), "sha256": C.sha256_file(a.clinical),
                              "columns_read": list(C.ALLOWED_CLINICAL_COLUMNS)}
    manifest = json.loads(p["manifest"].read_text()) if p["manifest"].exists() else {}
    out_obj = {"plan": "paper/trackC_plan_loop4_2026-12-13.md", "step": "pre-lock items 1-4 + C0",
               "outcomes_read": False, "created_utc": datetime.now(timezone.utc).isoformat(),
               "gdc_status": manifest.get("gdc_status"), "sources": {k: {kk: vv for kk, vv in v.items() if kk != "query"}
                                                                     for k, v in manifest.get("items", {}).items()},
               "inputs": inputs, **res}
    date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    out = a.out or C.OUTPUT / f"trackC_prelock_counts_{date}.json"
    C.write_json_new(out, C.clean_for_json(out_obj))
    c0 = res["c0_agreement_main_cohort"]
    print(f"wrote {out}\nmain n={res['cohort']['n_main']} ASCAT3 deleted={res['item1_ascat3_prevalence']['deleted']}")
    for k in ("ascat3_vs_absolute", "ascat3_vs_gistic"):
        print(k, {x: c0[k].get(x) for x in ("n", "discordant", "kappa")})


if __name__ == "__main__":
    main()
