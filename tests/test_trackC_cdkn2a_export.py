"""Track C loop 4 integration export (D9): schema, missingness flags, no outcomes, refusal guards."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))
import trackC_cdkn2a_common as C  # noqa: E402
import trackC_cdkn2a_export_covariates as X  # noqa: E402


def _toy_inputs(tmp_path):
    cache = tmp_path / "cache"
    cache.mkdir()
    pids = ["TCGA-02-0001", "TCGA-02-0002", "TCGA-06-0003", "TCGA-06-0004"]
    (cache / "idh_cbioportal.json").write_text(json.dumps(
        {"sequenced_patients": pids[:3], "idh_mutant_patients": ["TCGA-06-0003"]}))
    (cache / "star_primary_cases.json").write_text(json.dumps({"cases": ["TCGA-02-0001"]}))
    cn = pd.DataFrame({"pid": pids, "sample_barcode": [p + "-01A" for p in pids], "gene_name": ["CDKN2A"] * 4,
                       "copy_number": [0, 2, 0, 0], "min_copy_number": [0, 1, 0, 0]})
    cn.to_csv(cache / "cn_gene_level_ascat3.csv", index=False)
    cn.iloc[:1].to_csv(cache / "cn_gene_level_absolute.csv", index=False)
    pd.DataFrame({"pid": pids[:2], "sample_barcode": [p + "-01" for p in pids[:2]], "value": ["-2", "-1"]}).to_csv(
        cache / "gistic_cdkn2a.csv", index=False)
    pd.DataFrame({"pid": pids[:1], "mgmt_raw": ["METHYLATED"]}).to_csv(cache / "mgmt_cbioportal.csv", index=False)
    clin = tmp_path / "clin.csv"
    pd.DataFrame({"bcr_patient_barcode": pids, "year_of_diagnosis": ["2006", "2008", "2007", "2009"],
                  "radiation_any": ["TRUE"] * 4, "chemo_tmz": ["TRUE"] * 4, "age_at_diagnosis": ["55", None, "40", "60"],
                  "karnofsky_performance_status": ["90", "70", None, "80"],
                  "PFI": ["1"] * 4, "PFI_time": ["10"] * 4, "overall_survival": ["1"] * 4}).to_csv(clin, index=False)
    pur = tmp_path / "absolute.txt"
    pd.DataFrame({"array": ["TCGA-02-0001-01", "TCGA-02-0002-11"], "sample": ["x", "y"], "purity": ["0.8", "0.9"],
                  "ploidy": ["2", "2"]}).to_csv(pur, sep="\t", index=False)
    return cache, clin, pur


def test_export_strict_cohort_schema_and_flags(tmp_path):
    cache, clin, pur = _toy_inputs(tmp_path)
    out = tmp_path / "export.json"
    X.main(["--cache", str(cache), "--clinical", str(clin), "--purity", str(pur), "--out", str(out)])
    obj = json.loads(out.read_text())
    assert obj["outcomes_read"] is False
    # 0003 is IDH-mutant, 0004 not sequenced -> strict cohort = 0001, 0002
    assert obj["n"] == 2 and [r["pid"] for r in obj["patients"]] == ["TCGA-02-0001", "TCGA-02-0002"]
    r1, r2 = obj["patients"]
    assert r1["cdkn2a"] == {"ascat3": 1.0, "ascat2": None, "absolute": 1.0, "gistic": 1.0}
    assert r2["cdkn2a"] == {"ascat3": 0.0, "ascat2": None, "absolute": None, "gistic": 0.0}
    assert r1["mgmt_methylated"] == 1.0 and r2["mgmt_methylated"] is None
    assert r1["kps"] == 90.0 and r1["kps_ge_80"] == 1.0 and r2["kps_ge_80"] == 0.0
    assert r1["purity_absolute"] == 0.8 and r2["purity_absolute"] is None     # -11 normal array ignored
    assert r2["missing"]["age"] and r2["missing"]["mgmt"] and r2["missing"]["cdkn2a_absolute"]
    assert obj["missing_counts"]["purity_ascat"] == 2
    text = out.read_text()
    for banned in ("PFI", "overall_survival", "PFI_time"):
        assert banned not in json.dumps(obj["patients"])
    assert set(obj["schema"]) >= {"cdkn2a", "missing", "purity_absolute", "idh_call"}
    with pytest.raises(C.OverwriteRefusedError):
        X.main(["--cache", str(cache), "--clinical", str(clin), "--purity", str(pur), "--out", str(out)])
    assert json.loads(text) == obj


def test_export_refuses_without_caches(tmp_path):
    with pytest.raises(SystemExit, match="missing caches"):
        X.main(["--cache", str(tmp_path / "none"), "--out", str(tmp_path / "x.json")])
