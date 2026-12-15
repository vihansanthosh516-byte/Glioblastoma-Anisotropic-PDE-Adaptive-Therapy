"""Track C loop 4: label rules, caller-agreement metrics on toy inputs, outcome sealing and refusal guards."""
from __future__ import annotations

import io
import json
import math
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))
import trackC_cdkn2a_analysis as A  # noqa: E402
import trackC_cdkn2a_cohort as K  # noqa: E402
import trackC_cdkn2a_common as C  # noqa: E402
import trackC_cdkn2a_fetch as F  # noqa: E402
import trackC_cdkn2a_precision_gate as G  # noqa: E402
import trackC_cdkn2a_prelock as P  # noqa: E402
import trackC_cdkn2a_prelock_events as E  # noqa: E402


# ---- label rules ------------------------------------------------------------------------------
@pytest.mark.parametrize("v,exp", [(0, 1.0), ("0", 1.0), (0.0, 1.0), (1, 0.0), (2, 0.0), (5, 0.0)])
def test_gene_level_rule(v, exp):
    assert C.label_gene_level_cn(v) == exp


@pytest.mark.parametrize("v", [None, "", "NA", float("nan")])
def test_gene_level_missing(v):
    assert math.isnan(C.label_gene_level_cn(v))


def test_gene_level_rejects_negative():
    with pytest.raises(ValueError):
        C.label_gene_level_cn(-1)


@pytest.mark.parametrize("v,exp", [(-2, 1.0), ("-2", 1.0), (-1, 0.0), (0, 0.0), (1, 0.0), (2, 0.0)])
def test_gistic_rule(v, exp):
    assert C.label_gistic(v) == exp


def test_gistic_rejects_out_of_range():
    with pytest.raises(ValueError):
        C.label_gistic(-3)
    assert math.isnan(C.label_gistic(None))


def test_partial_deletion_counts_only_via_minimum():
    cn = pd.DataFrame({"pid": ["TCGA-02-0001", "TCGA-02-0002", "TCGA-02-0003"],
                       "sample_barcode": ["TCGA-02-0001-01A", "TCGA-02-0002-01A", "TCGA-02-0003-01A"],
                       "gene_name": ["CDKN2A"] * 3, "copy_number": [0, 1, 2], "min_copy_number": [0, 0, 1]})
    lab = K.gene_level_labels(cn, "ascat3").set_index("pid")
    assert lab.loc["TCGA-02-0001", "lab_ascat3"] == 1.0
    assert lab.loc["TCGA-02-0002", "lab_ascat3"] == 1.0          # partial: gene minimum 0 -> deleted
    assert lab.loc["TCGA-02-0002", "lab_ascat3_cn0"] == 0.0      # descriptive whole-gene rule disagrees
    assert lab.loc["TCGA-02-0003", "lab_ascat3"] == 0.0


def test_primary_aliquot_choice_and_conflict_flag():
    cn = pd.DataFrame({"pid": ["TCGA-02-0001"] * 3,
                       "sample_barcode": ["TCGA-02-0001-01B", "TCGA-02-0001-01A", "TCGA-02-0001-02A"],
                       "gene_name": ["CDKN2A"] * 3, "copy_number": [1, 0, 0], "min_copy_number": [1, 0, 0]})
    lab = K.gene_level_labels(cn, "ascat3").iloc[0]
    assert lab["lab_ascat3"] == 1.0                    # 01A chosen over 01B; 02A (recurrence) ignored
    assert lab["n_files_ascat3"] == 2 and bool(lab["conflict_ascat3"])


def test_mgmt_mapping_and_conflicts():
    mg = pd.DataFrame({"pid": ["A", "A", "B", "C", "D", "D"],
                       "mgmt_raw": ["METHYLATED", "methylated", "UNMETHYLATED", "NA", "METHYLATED", "UNMETHYLATED"]})
    v = K.mgmt_values(mg).set_index("pid")["mgmt"]
    assert v["A"] == 1.0 and v["B"] == 0.0 and math.isnan(v["D"]) and "C" not in v.index


# ---- agreement metrics on toy 2x2 --------------------------------------------------------------
def test_agreement_known_table():
    m = C.agreement_metrics(C.Table2x2(40, 10, 5, 45))
    assert m["n"] == 100 and m["discordant"] == 15
    assert m["kappa"] == pytest.approx(0.7)
    assert m["positive_agreement"] == pytest.approx(80 / 95)
    assert m["negative_agreement"] == pytest.approx(90 / 105)
    assert m["pabak"] == pytest.approx(0.7)
    assert m["mcnemar_exact_p"] == pytest.approx(0.30175781, abs=1e-6)
    assert m["kappa_ci95"][0] < 0.7 < m["kappa_ci95"][1]


def test_agreement_perfect_and_empty():
    m = C.agreement_metrics(C.Table2x2(30, 0, 0, 70))
    assert m["kappa"] == pytest.approx(1.0) and m["discordant"] == 0
    assert C.agreement_metrics(C.Table2x2(0, 0, 0, 0))["n"] == 0


def test_table_from_labels_drops_missing():
    ref = [1, 1, 0, 0, np.nan, 1]
    oth = [1, 0, 1, 0, 1, np.nan]
    assert C.table_from_labels(ref, oth) == C.Table2x2(1, 1, 1, 1)


def test_tss_and_cluster_merging():
    assert C.tss_from_barcode("TCGA-06-0125") == "06"
    with pytest.raises(ValueError):
        C.tss_from_barcode("XYZ")
    tss = pd.Series(["06"] * 5 + ["02"] * 3 + ["14"] * 2 + ["19"])
    merged = C.merge_small_sites(tss)
    assert set(merged) == {"06", "02", "merged_small"}
    s = C.cluster_summary(tss)
    assert s["n_clusters_after_merge"] == 3 and s["bootstrap_unit"] == "patient"


# ---- outcome sealing ------------------------------------------------------------------------------
@pytest.mark.parametrize("col", ["PFI", "PFI_time", "OS", "OS.time", "overall_survival", "days_to_death",
                                 "vital_status", "days_to_last_followup", "DSS_time", "new_tumor_event_after_initial_treatment"])
def test_outcome_columns_refused(col):
    with pytest.raises(C.SealedOutcomeError):
        C.assert_no_outcome_columns(["age_at_diagnosis", col])


def test_allowlist_is_outcome_free():
    C.assert_no_outcome_columns(C.ALLOWED_CLINICAL_COLUMNS)


def test_clinical_loader_reads_only_allowlisted_columns(tmp_path):
    csv = tmp_path / "clin.csv"
    pd.DataFrame({"bcr_patient_barcode": ["TCGA-02-0001", "TCGA-02-0001", "TCGA-06-0002"],
                  "age_at_diagnosis": ["50", "50", "61"], "PFI": ["1", "1", "0"], "PFI_time": ["100", "100", "900"],
                  "overall_survival": ["1", "1", "0"], "karnofsky_performance_status": ["80", None, "60"]}).to_csv(csv, index=False)
    d = C.load_clinical_covariates(csv)
    assert not any(C.OUTCOME_COLUMN_PATTERN.search(c) for c in d.columns)
    assert len(d) == 2 and set(d["pid"]) == {"TCGA-02-0001", "TCGA-06-0002"}
    cov = C.parse_covariates(d).set_index("pid")
    assert cov.loc["TCGA-02-0001", "kps80"] == 1.0 and cov.loc["TCGA-06-0002", "kps80"] == 0.0


# ---- refusal guards ------------------------------------------------------------------------------
def test_write_json_new_refuses_overwrite(tmp_path):
    p = tmp_path / "x.json"
    C.write_json_new(p, {"a": 1})
    with pytest.raises(C.OverwriteRefusedError):
        C.write_json_new(p, {"a": 2})
    assert json.loads(p.read_text()) == {"a": 1}


GH_URL = "https://github.com/user1/Repo-Name/releases/tag/prereg-light-2026-12-15"


def _make_lock(tmp_path, url="https://osf.io/abcde", code=None, ts="2026-12-20T10:00:00Z", gate_mode="gate",
               lock_gate_mode=None):
    src = tmp_path / "src"
    src.mkdir()
    for n in C.FROZEN_CODE_FILES:
        (src / n).write_text(f"# {n}\n")
    jc = tmp_path / "counts.json"
    jg = tmp_path / "gate.json"
    jc.write_text("{}")
    jg.write_text(json.dumps({"mode": gate_mode}))
    lock = tmp_path / "lock.md"
    lock.write_text("\n".join([
        f"REGISTRATION_URL: {url}", f"REGISTRATION_TIMESTAMP: {ts}", "PREREG_TYPE: light",
        f"ANALYSIS_CODE_SHA256: {code or C.frozen_code_hash(src)}",
        f"PRELOCK_COUNTS_JSON: {jc}", f"PRELOCK_COUNTS_SHA256: {C.sha256_file(jc)}",
        f"PRECISION_GATE_JSON: {jg}", f"PRECISION_GATE_SHA256: {C.sha256_file(jg)}",
        f"GATE_MODE: {lock_gate_mode or gate_mode}",
        "EXPOSURE_CHECK: unexposed", f"GIT_TAG: {C.LOCK_TAG}"]))
    return lock, src


def test_lock_gate_accepts_github_tag_url_and_planning_gate(tmp_path):
    lock, src = _make_lock(tmp_path, url=GH_URL, gate_mode="planning")
    f = C.check_lock(lock, src, tmp_path, check_tag=False)
    assert f["_tags_required"] == [C.LOCK_TAG, "prereg-light-2026-12-15"]


def test_lock_gate_refuses_gate_mode_mismatch(tmp_path):
    lock, src = _make_lock(tmp_path, gate_mode="planning", lock_gate_mode="gate")
    with pytest.raises(C.SealedOutcomeError, match="GATE_MODE"):
        C.check_lock(lock, src, tmp_path, check_tag=False)


def test_lock_gate_refuses_non_release_github_url(tmp_path):
    lock, src = _make_lock(tmp_path, url="https://github.com/user1/Repo/blob/main/x.md")
    with pytest.raises(C.SealedOutcomeError, match="GitHub"):
        C.check_lock(lock, src, tmp_path, check_tag=False)


def test_lock_gate_passes_only_when_complete(tmp_path):
    lock, src = _make_lock(tmp_path)
    f = C.check_lock(lock, src, tmp_path, check_tag=False)
    assert f["REGISTRATION_URL"] == "https://osf.io/abcde"


def test_lock_gate_refusals(tmp_path):
    with pytest.raises(C.SealedOutcomeError, match="missing"):
        C.check_lock(tmp_path / "nope.md", check_tag=False)
    lock, src = _make_lock(tmp_path)
    good = lock.read_text()
    for bad, msg in [(good.replace("https://osf.io/abcde", "TBD"), "placeholder"),
                     (good.replace("https://osf.io/abcde", "https://example.com/x"), "OSF"),
                     (good.replace("2026-12-20T10:00:00Z", "yesterday"), "ISO"),
                     ("\n".join(l for l in good.splitlines() if not l.startswith("GIT_TAG")), "lacks")]:
        lock.write_text(bad)
        with pytest.raises(C.SealedOutcomeError, match=msg):
            C.check_lock(lock, src, tmp_path, check_tag=False)
    lock.write_text(good)
    (src / "trackC_cdkn2a_stats.py").write_text("# edited after lock\n")
    with pytest.raises(C.SealedOutcomeError, match="code changed"):
        C.check_lock(lock, src, tmp_path, check_tag=False)


def test_lock_gate_requires_git_tag(tmp_path):
    lock, src = _make_lock(tmp_path)
    if C.git_tag_exists(C.LOCK_TAG):
        pytest.skip("tag exists in this repository")
    with pytest.raises(C.SealedOutcomeError, match="tag"):
        C.check_lock(lock, src, tmp_path, check_tag=True)


def test_real_analysis_refuses_without_lock():
    if C.LOCK_FILE.exists():
        pytest.skip("a lock file exists; refusal path not testable here")
    if C.POSTLOCK_OUTDIR.exists():
        pytest.skip("post-lock output already exists")
    with pytest.raises(C.SealedOutcomeError):
        A.main(["--real"])
    assert not C.POSTLOCK_OUTDIR.exists()


def test_real_analysis_rejects_config_overrides():
    with pytest.raises(SystemExit):
        A.main(["--real", "--B", "10"])


def test_load_real_frame_requires_lock_dict():
    with pytest.raises(C.SealedOutcomeError):
        A.load_real_frame({})


def test_prelock_events_refuses_without_flag():
    with pytest.raises(SystemExit, match="refusing"):
        E.main([])


def test_prelock_events_counts_have_no_exposure_split():
    out = pd.DataFrame({"pid": ["a", "b", "c", "d"], "overall_survival": ["1", "1", "0", "1"],
                        "overall_survival_time": ["50", "200", "400", "300"], "PFI": ["1", "1", "1", "0"],
                        "PFI_time": ["30", "100", "150", "500"]})
    r = E.count_events(pd.Series(["a", "b", "c"]), out)
    assert r["OS"] == {"n_with_outcome": 3, "n_event_free_at_landmark": 2, "events_after_landmark": 1}
    assert r["PFI"] == {"n_with_outcome": 3, "n_event_free_at_landmark": 2, "events_after_landmark": 2}


# ---- fetch parsers on toy payloads ---------------------------------------------------------------
GENE_TSV = ("gene_id\tgene_name\tchromosome\tstart\tend\tcopy_number\tmin_copy_number\tmax_copy_number\n"
            "ENSG1\tCDKN2A\tchr9\t1\t2\t0\t0\t1\nENSG2\tEGFR\tchr7\t1\t2\t5\t5\t5\n")


def test_parse_gene_level_and_tar():
    g = F.parse_gene_level_tsv(GENE_TSV)
    assert list(g["gene_name"]) == ["CDKN2A"]
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        data = GENE_TSV.encode()
        ti = tarfile.TarInfo("fid1/x.gene_level_copy_number.v36.tsv")
        ti.size = len(data)
        tf.addfile(ti, io.BytesIO(data))
        ti2 = tarfile.TarInfo("MANIFEST.txt")
        ti2.size = 3
        tf.addfile(ti2, io.BytesIO(b"abc"))
    members = F.parse_tar_members(buf.getvalue())
    assert "fid1/x.gene_level_copy_number.v36.tsv" in members
    with pytest.raises(ValueError):
        F.parse_gene_level_tsv("gene_name\tcopy_number\nCDKN2A\t0\n")


def test_parse_gistic_by_genes():
    txt = "Gene Symbol\tLocus ID\tCytoband\tTCGA-02-0001-01C-01D-0182-01\tTCGA-06-0002-01A-01D-0182-01\n" \
          "CDKN2A\t1029\t9p21.3\t-2\t0\nEGFR\t1956\t7p11.2\t2\t2\n"
    g = F.parse_gistic_by_genes(txt)
    assert list(g["value"]) == ["-2", "0"] and list(g["pid"]) == ["TCGA-02-0001", "TCGA-06-0002"]
    lab = K.gistic_labels(g).set_index("pid")["lab_gistic"]
    assert lab["TCGA-02-0001"] == 1.0 and lab["TCGA-06-0002"] == 0.0


def test_tumour_sample_barcode_skips_normals():
    hit = {"file_id": "f", "cases": [{"submitter_id": "TCGA-02-0001", "samples": [
        {"submitter_id": "TCGA-02-0001-10A", "sample_type": "Blood Derived Normal"},
        {"submitter_id": "TCGA-02-0001-01C", "sample_type": "Primary Tumor"}]}]}
    assert F.tumour_sample_barcode(hit) == ("TCGA-02-0001", "TCGA-02-0001-01C")


# ---- pre-lock counts on a toy frame ---------------------------------------------------------------
def test_prelock_counts_on_synthetic_frame():
    df, _ = A.simulate_cohort(3)
    df = df.drop(columns=[c for c in df.columns if c.startswith(("OS_", "PFI_"))])
    res = P.build_counts(df)
    assert res["cohort"]["n_main"] == 143
    c0 = res["c0_agreement_main_cohort"]["ascat3_vs_absolute"]
    assert c0["n"] == res["item2_label_coverage"]["absolute"]["S_a"]
    assert c0["discordant"] == c0["table"]["ref_only"] + c0["table"]["other_only"]
    assert res["feasibility_stop"]["c1_dropped"] is False
    assert "NOT RUN" in res["item5"]


def test_precision_gate_on_toy_tables():
    near_perfect = C.Table2x2(78, 2, 2, 61)
    r = G.simulate_gate(near_perfect, 125, 0.85, n_sim=200, seed=1)
    assert r["evaluable"] and r["expected_events_discordant"] < 10 and r["pass"] is False
    noisy = C.Table2x2(60, 20, 20, 43)
    r2 = G.simulate_gate(noisy, 125, 0.85, n_sim=200, seed=1)
    assert r2["expected_events_discordant"] > 10
    assert r2["projected_ci_half_width"] > r["projected_ci_half_width"]
    assert G.simulate_gate(C.Table2x2(0, 0, 5, 5), 50, 0.8, n_sim=10)["evaluable"] is False


def test_censoring_rate_solver():
    lam = np.array([1.0, 1.5])
    mu = G.censoring_rate_for_event_fraction(lam, 0.7)
    assert np.mean(lam / (lam + mu)) == pytest.approx(0.7)
    assert G.censoring_rate_for_event_fraction(lam, 1.0) == 0.0
