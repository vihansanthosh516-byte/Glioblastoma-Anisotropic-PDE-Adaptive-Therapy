"""Refusal guards and track interfaces of the loop-4 integration (integration_qba_io)."""
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parent.parent / "src"
sys.path.insert(0, str(SRC))

import integration_qba_io as io  # noqa: E402
import integration_qba_pipeline as P  # noqa: E402

GOOD_URL = "https://example.org/repo/releases/tag/test-tag"
TAG = "test-tag"
HEX = "a" * 64


def _track_b(k=12, n=60, **over):
    lo, hi = io.clopper_pearson(k, n)
    d = {"schema": io.SCHEMA, "track": "B", "plan_file": "paper/trackB_plan_loop4_2026-12-13.md",
         "prereg_tag": "trackB-prereg-loop4", "registration_url": GOOD_URL,
         "generated_by": {"script": "src/trackB_x.py", "sha256": HEX}, "exposure_status": "possibly_exposed",
         "b2": {"numerator": k, "denominator": n, "ci_method": "clopper-pearson", "ci95": [lo, hi]},
         "b2_decision_row": "a" if lo > 0.40 else "c",
         "b2_by_mgmt": {"methylated": {"numerator": 7, "denominator": 25},
                        "unmethylated": {"numerator": 3, "denominator": 20}}}
    d.update(over)
    return d


def _track_c(**over):
    d = {"schema": io.SCHEMA, "track": "C", "plan_file": "paper/trackC_plan_loop4_2026-12-13.md",
         "prereg_tag": "trackC-prereg-loop4", "registration_url": GOOD_URL,
         "generated_by": {"script": "src/trackC_x.py", "sha256": HEX}, "contains_outcomes": False,
         "c0": {"tables": {"ascat3_vs_absolute": {"both_del": 70, "ref_only": 6, "alt_only": 4, "neither": 70}}},
         "covariates": {"cdkn2a_hd_prevalence": 0.55,
                        "mgmt_methylated_by_cdkn2a": {"hd": {"methylated": 30, "known": 80},
                                                      "no_hd": {"methylated": 30, "known": 65}},
                        "age_mean_sd_by_cdkn2a": {"hd": [61.0, 11.0], "no_hd": [58.0, 12.0]}}}
    d.update(over)
    return d


def _write(root: Path, rel: Path, obj) -> Path:
    p = root / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj) if not isinstance(obj, str) else obj, encoding="utf-8")
    return p


def _git(root: Path, *args: str) -> None:
    subprocess.run(["git", "-C", str(root), "-c", "user.name=t", "-c", "user.email=t@example.org",
                    "-c", "commit.gpgsign=false", *args], check=True, capture_output=True, timeout=60)


def _tag(root: Path) -> None:
    _git(root, "init", "-q")
    _git(root, "add", ".")
    _git(root, "commit", "-q", "-m", "lock")
    _git(root, "tag", TAG)


def _full_setup(root: Path, url=GOOD_URL, rule=io.B2_RULE, b=None, c=None):
    _write(root, io.TRACKB_REL, b or _track_b())
    _write(root, io.TRACKC_REL, c or _track_c())
    plan = _write(root, Path("paper/plan.md"), "plan")
    lines = [f"REGISTRATION_URL: {url}", f"B2_TRANSPORT_RULE: {rule}", f"GIT_TAG: {TAG}", "## Manifest"]
    for rel in (Path("paper/plan.md"), io.TRACKB_REL, io.TRACKC_REL):
        lines.append(f"- sha256: {io.sha256_file(root / rel)}  {rel.as_posix()}")
    _write(root, io.LOCK_REL, "\n".join(lines))
    return plan


def test_refuses_when_nothing_exists(tmp_path):
    with pytest.raises(io.IntegrationLockError, match="missing"):
        io.require_real_inputs(tmp_path)


def test_prelock_trackB_files_do_not_satisfy_interface(tmp_path):
    _write(tmp_path, Path("output/trackB_dates_only_prelock_2026-12-13.json"), {"x": 1})
    _write(tmp_path, Path("output/trackB_precision_projection_2026-12-13.json"), {"x": 1})
    with pytest.raises(io.IntegrationLockError, match="trackB_integration_inputs"):
        io.require_real_inputs(tmp_path)


def test_refuses_without_track_c(tmp_path):
    _full_setup(tmp_path)
    (tmp_path / io.TRACKC_REL).unlink()
    with pytest.raises(io.IntegrationLockError, match="trackC_integration_inputs"):
        io.require_real_inputs(tmp_path)


def test_refuses_without_lock_file(tmp_path):
    _full_setup(tmp_path)
    (tmp_path / io.LOCK_REL).unlink()
    with pytest.raises(io.IntegrationLockError, match="integration_lock_2026-12-13.md"):
        io.require_real_inputs(tmp_path)


@pytest.mark.parametrize("url", ["<PENDING - user must register on OSF and paste URL>", "TBD", "osf.io/abc"])
def test_refuses_placeholder_registration_url(tmp_path, url):
    _full_setup(tmp_path, url=url)
    with pytest.raises(io.IntegrationLockError, match="REGISTRATION_URL"):
        io.require_real_inputs(tmp_path)


def test_refuses_missing_b2_rule(tmp_path):
    _full_setup(tmp_path, rule="whatever")
    with pytest.raises(io.IntegrationLockError, match="B2_TRANSPORT_RULE"):
        io.require_real_inputs(tmp_path)


def test_refuses_when_locked_file_changed(tmp_path):
    plan = _full_setup(tmp_path)
    plan.write_text("plan edited after lock", encoding="utf-8")
    with pytest.raises(io.IntegrationLockError, match="changed since lock"):
        io.require_real_inputs(tmp_path)


def test_refuses_when_lock_does_not_hash_track_files(tmp_path):
    _full_setup(tmp_path)
    lock = tmp_path / io.LOCK_REL
    kept = [ln for ln in lock.read_text(encoding="utf-8").splitlines() if "trackC_integration" not in ln]
    lock.write_text("\n".join(kept), encoding="utf-8")
    with pytest.raises(io.IntegrationLockError, match="must hash"):
        io.require_real_inputs(tmp_path)


def test_refuses_without_git_tag_or_with_edited_lock(tmp_path):
    _full_setup(tmp_path)
    _git(tmp_path, "init", "-q")
    with pytest.raises(io.IntegrationLockError, match="does not exist"):
        io.require_real_inputs(tmp_path)
    _tag(tmp_path)
    io.require_real_inputs(tmp_path)
    lock = tmp_path / io.LOCK_REL
    lock.write_text(lock.read_text(encoding="utf-8") + "\nedited after tagging", encoding="utf-8")
    with pytest.raises(io.IntegrationLockError, match="differs from the version in git tag"):
        io.require_real_inputs(tmp_path)


def test_refuses_git_tag_not_matching_url(tmp_path):
    _full_setup(tmp_path, url="https://example.org/repo/releases/tag/other")
    with pytest.raises(io.IntegrationLockError, match="GIT_TAG"):
        io.require_real_inputs(tmp_path)


def test_lf_hash_ignores_line_endings_but_not_content(tmp_path):
    a, b, c = tmp_path / "a", tmp_path / "b", tmp_path / "c"
    a.write_bytes(b"x\ny\n"); b.write_bytes(b"x\r\ny\r\n"); c.write_bytes(b"x\nz\n")
    assert io.sha256_lf(a) == io.sha256_lf(b) != io.sha256_lf(c)


def test_accepts_complete_valid_inputs(tmp_path):
    _full_setup(tmp_path)
    _tag(tmp_path)
    got = io.require_real_inputs(tmp_path)
    assert got.track_b.b2_numerator == 12 and got.lock.registration_url == GOOD_URL
    assert got.track_c.c0_lower_bounds["ascat3_vs_absolute"] == pytest.approx(10 / 150 / 2)
    ov = io.scenario_overrides_from_track_c(got.track_c)
    assert ov["mgmt_prev_x0"] == pytest.approx(30 / 65)


def test_track_c_outcome_keys_rejected(tmp_path):
    for bad in ({"c1": {"delta": 0.1}}, {"extra": {"PFI.time": 3}}, {"extra": [{"OS_months": 1}]}):
        p = _write(tmp_path, io.TRACKC_REL, _track_c(**bad))
        with pytest.raises(io.IntegrationInputError, match="outcome-named"):
            io.validate_track_c(p)
    p = _write(tmp_path, io.TRACKC_REL, _track_c(contains_outcomes=True))
    with pytest.raises(io.IntegrationInputError, match="contains_outcomes"):
        io.validate_track_c(p)


def test_track_b_inconsistent_ci_or_row_rejected(tmp_path):
    p = _write(tmp_path, io.TRACKB_REL, _track_b(b2={"numerator": 12, "denominator": 60, "ci95": [0.1, 0.3]}))
    with pytest.raises(io.IntegrationInputError, match="Clopper-Pearson"):
        io.validate_track_b(p)
    p = _write(tmp_path, io.TRACKB_REL, _track_b(b2_decision_row="a"))  # CI lower bound 0.108: not row a
    with pytest.raises(io.IntegrationInputError, match="inconsistent with CI lower bound"):
        io.validate_track_b(p)
    p = _write(tmp_path, io.TRACKB_REL, _track_b(b2_decision_row="g"))
    with pytest.raises(io.IntegrationInputError, match="one of a-f"):
        io.validate_track_b(p)
    p = _write(tmp_path, io.TRACKB_REL, _track_b(registration_url="pending"))
    with pytest.raises(io.IntegrationInputError, match="registration_url"):
        io.validate_track_b(p)


def test_b2_transport_rule_loop5():
    assert io.b2_joins_transport(0.10, io.B2_RULE)
    assert io.b2_joins_transport(0.40, io.B2_RULE)
    assert not io.b2_joins_transport(0.41, io.B2_RULE)
    for bad in ("trackB_section9", "always"):
        with pytest.raises(io.IntegrationLockError):
            io.b2_joins_transport(0.10, bad)
    # a CI entirely above 0.40 must be labelled row a
    k, n = 40, 60
    lo, hi = io.clopper_pearson(k, n)
    assert lo > 0.40


def test_track_b_row_a_validates(tmp_path):
    p = _write(tmp_path, io.TRACKB_REL, _track_b(k=40, n=60))
    assert io.validate_track_b(p).b2_row == "a"


def _handoff(tp=29, fp=8, tn=24, fn=1):
    # Schema as reported for the real handoff (plan loop 5 0b-D8): confusion + operating blocks.
    return {"confusion": {"tp": tp, "fp": fp, "tn": tn, "fn": fn},
            "operating": {"sensitivity": {"numerator": tp, "denominator": tp + fn, "estimate": tp / (tp + fn),
                                          "exact95": [0.83, 0.999]},
                          "specificity": {"numerator": tn, "denominator": tn + fp, "estimate": tn / (tn + fp),
                                          "exact95": [0.566, 0.885]}}}


def test_track_a_loader_exact_schema(tmp_path):
    p = _write(tmp_path, Path("a.json"), _handoff())
    got = io.load_track_a(p, expected_sha256=io.sha256_file(p))
    assert (got["tp"], got["fn"], got["tn"], got["fp"]) == (29, 1, 24, 8)
    assert io.jeffreys_priors(got) == {"se": (29.5, 1.5), "sp": (24.5, 8.5)}


def test_track_a_loader_refusals(tmp_path):
    p = _write(tmp_path, Path("a.json"), _handoff())
    with pytest.raises(io.IntegrationInputError, match="differs from locked"):
        io.load_track_a(p)  # default expects the real handoff hash
    p = _write(tmp_path, Path("b.json"), _handoff(tp=28, fn=2))
    with pytest.raises(io.IntegrationInputError, match="plan-locked"):
        io.load_track_a(p, expected_sha256=io.sha256_file(p))
    bad = _handoff()
    bad["operating"]["specificity"]["denominator"] = 31
    p = _write(tmp_path, Path("c.json"), bad)
    with pytest.raises(io.IntegrationInputError, match="operating.specificity"):
        io.load_track_a(p, expected_sha256=io.sha256_file(p))
    p = _write(tmp_path, Path("d.json"), {"nothing": 1})
    with pytest.raises(io.IntegrationInputError, match="confusion"):
        io.load_track_a(p, expected_sha256=io.sha256_file(p))
    with pytest.raises(io.IntegrationInputError, match="not found"):
        io.load_track_a(tmp_path / "missing.json")
    assert io.TRACKA_SHA256 == "a98a39a1ae5e3a826e98122bbaf1253723f23808043f32ce62828f375f637f74"


def test_pipeline_real_mode_refuses(tmp_path):
    with pytest.raises(io.IntegrationLockError):
        P.run_real(tmp_path)


def test_integration_sources_never_read_raw_outcome_tables():
    banned = re.compile(r"read_csv|read_excel|read_table|\.xlsx|\.tsv|AnonymDeath|Response_|PFI\.time|OS\.time")
    for f in sorted(SRC.glob("integration_qba_*.py")):
        text = f.read_text(encoding="utf-8")
        assert not banned.search(text), f"{f.name}: {banned.search(text).group(0)}"


def test_q2_not_run_without_extracted_rows():
    q2 = P.q2_restricted(io.LITERATURE["published_rows"])
    assert q2["run"] is False


def test_synthetic_pipeline_end_to_end(tmp_path):
    out = tmp_path / "synthetic.json"
    res = P.run_synthetic(reps=3, q1_reps=2, sign_reps=5, q3_reps=4, pba_draws=3, seed=5, out_path=out,
                          include_pairwise=False)
    assert out.exists() and out.stat().st_size > 1000
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["label"].startswith("SYNTHETIC")
    for key in ("q3_closed_form", "enrolment", "transport_literature_only", "ademp", "q1_forward",
                "q3_simulation_subset", "pba_demo", "q2", "pilot_timing", "compute_projection"):
        assert key in data, key
    assert len(data["ademp"]) == 25
    summ = data["ademp_summary"]
    assert {"bias_reduced", "mle_before_remedy"} <= set(summ["bias_gate_d7"])
    assert "plan_6_5_consequence" in summ
    assert res["transport_literature_only"]["dersimonian_laird"]["tau"] == pytest.approx(0.58, abs=0.005)
