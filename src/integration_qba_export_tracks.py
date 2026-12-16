"""Convert finished Track B and Track C result files into the integration-io/1 export files.

No number is altered: counts and the Clopper-Pearson CI are copied. The only computed values are
Track C's covariate summaries (MGMT by CDKN2A, age mean/SD by CDKN2A, KPS shift), which are
tabulated from the covariate-only patient rows and cross-checked against Track C's own counts.

Track C outcome results (output/trackC_postlock_loop4/results.json) are NOT opened: the plan
gives C1/C2 no role in the integration (section 4) and the interface refuses outcome keys.

Usage: .venv\\Scripts\\python.exe -W ignore src\\integration_qba_export_tracks.py
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np

_SRC = Path(__file__).resolve().parent
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from integration_qba_io import (  # noqa: E402
    PROJECT_ROOT, SCHEMA, TRACKB_REL, TRACKC_REL, IntegrationInputError, sha256_file, sha256_lf,
    validate_track_b, validate_track_c,
)

B_RESULT = Path("output/trackB_audit_result_2026-12-13.json")
C_COUNTS = Path("output/trackC_prelock_counts_2026-12-15.json")
C_COVARIATES = Path("output/trackC_covariates_for_integration_2026-12-15.json")
TAG = "prereg-light-2026-12-15"
TAG_URL = ("https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy"
           f"/releases/tag/{TAG}")


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise IntegrationInputError(message)


def build_track_b(result: dict) -> dict:
    _require(result.get("mode") == "REAL", "Track B result is not a REAL run")
    _require(result["registration_url"] == TAG_URL, "Track B registration URL is not the expected tag")
    b2, sec9, mgmt = result["B2"], result["b2_comparison_section9"], result["mgmt_complete_case"]["B2"]
    _require(sec9["ci95"] == b2["ci95_clopper_pearson"], "Track B section 9 CI differs from the B2 CI")
    _require(sec9["reportable"] is True, "Track B marks B2 as not reportable")
    row = re.match(r"^([a-f])_", sec9["case"])
    _require(row is not None, f"cannot read a section 9 row from {sec9['case']!r}")
    groups = ("negative", "positive", "missing_or_unusable")
    _require(sum(mgmt[g]["n"] for g in groups) == b2["n"], "B2-by-MGMT denominators do not sum to B2")
    _require(sum(mgmt[g]["events"] for g in groups) == b2["x"], "B2-by-MGMT numerators do not sum to B2")

    def cell(group: str) -> dict:
        return {"numerator": mgmt[group]["events"], "denominator": mgmt[group]["n"]}

    return {
        # Track B lock, exposure section and deviation 5: B2 is exposed.
        "exposure_status": "exposed",
        "b2": {"numerator": b2["x"], "denominator": b2["n"], "ci_method": "clopper-pearson",
               "ci95": b2["ci95_clopper_pearson"]},
        "b2_decision_row": row.group(1), "b2_case_as_reported": sec9["case"],
        # Assumption (no data dictionary): Burdenko MGMT 'positive' means promoter methylated.
        "b2_by_mgmt": {"methylated": cell("positive"), "unmethylated": cell("negative"),
                       "unknown": cell("missing_or_unusable")},
        "mgmt_coding_assumption": "Burdenko MGMT 'positive' = methylated; undocumented in the source",
    }


def build_track_c(counts: dict, cov: dict) -> dict:
    _require(counts.get("outcomes_read") is False and cov.get("outcomes_read") is False,
             "a Track C input reports that outcomes were read")
    rows = cov["patients"]
    _require(len(rows) == cov["n"] == counts["cohort"]["n_main"], "Track C cohort sizes disagree")
    hd = np.array([r["cdkn2a"]["ascat3"] for r in rows])
    _require(set(hd.tolist()) == {0, 1}, "ASCAT3 label must be 0/1 for every patient")
    _require(int(hd.sum()) == counts["item1_ascat3_prevalence"]["deleted"], "ASCAT3 deleted count disagrees")

    tables = {}
    for out_name, src_name, caller in (("ascat3_vs_absolute", "ascat3_vs_absolute", "absolute"),
                                       ("ascat3_vs_gistic2", "ascat3_vs_gistic", "gistic")):
        t = counts["c0_agreement_main_cohort"][src_name]["table"]
        tables[out_name] = {"both_del": t["both_deleted"], "ref_only": t["ref_only"],
                            "alt_only": t["other_only"], "neither": t["neither"]}
        pairs = [(a, r["cdkn2a"][caller]) for a, r in zip(hd.tolist(), rows) if r["cdkn2a"][caller] is not None]
        again = {"both_del": pairs.count((1, 1)), "ref_only": pairs.count((1, 0)),
                 "alt_only": pairs.count((0, 1)), "neither": pairs.count((0, 0))}
        _require(again == tables[out_name], f"{out_name}: patient rows give {again}, counts file {tables[out_name]}")

    def column(name: str, group: int) -> np.ndarray:
        return np.array([r[name] for r, h in zip(rows, hd) if h == group and r[name] is not None], dtype=float)

    mgmt = {lab: {"methylated": int(column("mgmt_methylated", g).sum()), "known": int(column("mgmt_methylated", g).size)}
            for lab, g in (("hd", 1), ("no_hd", 0))}
    _require(mgmt["hd"]["methylated"] + mgmt["no_hd"]["methylated"] == counts["item4_covariates"]["mgmt_methylated"],
             "MGMT methylated count disagrees with the counts file")
    _require(mgmt["hd"]["known"] + mgmt["no_hd"]["known"] == counts["item4_covariates"]["mgmt"]["available"],
             "MGMT known count disagrees with the counts file")
    age = {lab: [float(column("age_years", g).mean()), float(column("age_years", g).std(ddof=1))]
           for lab, g in (("hd", 1), ("no_hd", 0))}
    k1, k0 = column("kps", 1), column("kps", 0)
    kps_sd = math.sqrt((k1.var(ddof=1) + k0.var(ddof=1)) / 2.0)
    return {
        "contains_outcomes": False,
        "c0": {"n": len(rows), "tables": tables},
        "covariates": {"n": len(rows), "cdkn2a_hd_prevalence": int(hd.sum()) / len(rows),
                       "mgmt_methylated_by_cdkn2a": mgmt, "age_mean_sd_by_cdkn2a": age,
                       "kps_shift_sd_by_cdkn2a": float((k1.mean() - k0.mean()) / kps_sd),
                       "kps_known_by_cdkn2a": {"hd": int(k1.size), "no_hd": int(k0.size)}},
    }


def _header(root: Path, track: str, plan: str, sources: list[Path]) -> dict:
    me = Path(__file__).resolve()
    return {"schema": SCHEMA, "track": track, "plan_file": plan, "prereg_tag": TAG, "registration_url": TAG_URL,
            "generated_by": {"script": f"src/{me.name}", "sha256": sha256_lf(me), "sha256_kind": "LF-normalised"},
            "source_files": {p.as_posix(): sha256_file(root / p) for p in sources}}


def _load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def export(root: Path = PROJECT_ROOT) -> tuple[Path, Path]:
    b = {**_header(root, "B", "paper/trackB_plan_loop5_2026-12-14.md", [B_RESULT]),
         **build_track_b(_load(root / B_RESULT))}
    c = {**_header(root, "C", "paper/trackC_plan_loop4_2026-12-13.md", [C_COUNTS, C_COVARIATES]),
         **build_track_c(_load(root / C_COUNTS), _load(root / C_COVARIATES))}
    for rel, obj in ((TRACKB_REL, b), (TRACKC_REL, c)):
        (root / rel).write_text(json.dumps(obj, indent=1) + "\n", encoding="utf-8", newline="\n")
    validate_track_b(root / TRACKB_REL)
    validate_track_c(root / TRACKC_REL)
    return root / TRACKB_REL, root / TRACKC_REL


if __name__ == "__main__":
    for written in export():
        print(f"wrote {written} sha256 {sha256_file(written)}")
