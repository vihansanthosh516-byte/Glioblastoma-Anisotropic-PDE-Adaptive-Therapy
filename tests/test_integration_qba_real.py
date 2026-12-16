"""Track exports and the real-mode pipeline, on fabricated fixtures only (no track result is read)."""
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import integration_qba_export_tracks as ex  # noqa: E402
import integration_qba_io as io  # noqa: E402
import integration_qba_pipeline as P  # noqa: E402
from test_integration_qba_io import _full_setup, _tag, _track_b  # noqa: E402

FAKE_A = {"tp": 29, "fn": 1, "tn": 24, "fp": 8, "sha256": "f" * 64}


def _b_result(k=12, n=60):
    ci = list(io.clopper_pearson(k, n))
    return {"mode": "REAL", "registration_url": ex.TAG_URL,
            "B2": {"x": k, "n": n, "ci95_clopper_pearson": ci},
            "b2_comparison_section9": {"case": "d_contains_both", "ci95": ci, "reportable": True},
            "mgmt_complete_case": {"B2": {"negative": {"n": 25, "events": 4}, "positive": {"n": 20, "events": 5},
                                          "missing_or_unusable": {"n": 15, "events": 3}}}}


def _c_inputs():
    rows = []
    for i in range(40):
        hd = int(i < 22)
        rows.append({"cdkn2a": {"ascat3": hd, "absolute": 1 if i < 25 else 0, "gistic": None if i == 0 else hd},
                     "mgmt_methylated": None if i % 10 == 9 else i % 2, "age_years": 50.0 + i % 13,
                     "kps": None if i % 7 == 0 else 60.0 + 10 * (i % 4)})
    meth = sum(r["mgmt_methylated"] or 0 for r in rows)
    known = sum(r["mgmt_methylated"] is not None for r in rows)
    counts = {"outcomes_read": False, "cohort": {"n_main": 40}, "item1_ascat3_prevalence": {"deleted": 22},
              "c0_agreement_main_cohort": {
                  "ascat3_vs_absolute": {"table": {"both_deleted": 22, "ref_only": 0, "other_only": 3, "neither": 15}},
                  "ascat3_vs_gistic": {"table": {"both_deleted": 21, "ref_only": 0, "other_only": 0, "neither": 18}}},
              "item4_covariates": {"mgmt_methylated": meth, "mgmt": {"available": known}}}
    return counts, {"outcomes_read": False, "n": 40, "patients": rows}


def test_export_copies_numbers_and_validates(tmp_path):
    (tmp_path / "output").mkdir()
    counts, cov = _c_inputs()
    for rel, obj in ((ex.B_RESULT, _b_result()), (ex.C_COUNTS, counts), (ex.C_COVARIATES, cov)):
        (tmp_path / rel).write_text(json.dumps(obj), encoding="utf-8")
    pb, pc = ex.export(tmp_path)
    b, c = io.validate_track_b(pb), io.validate_track_c(pc)
    assert (b.b2_numerator, b.b2_denominator, b.b2_row, b.exposure_status) == (12, 60, "d", "exposed")
    assert b.b2_by_mgmt["methylated"] == {"numerator": 5, "denominator": 20}
    assert c.c0_tables["ascat3_vs_absolute"] == {"both_del": 22, "ref_only": 0, "alt_only": 3, "neither": 15}
    assert c.covariates["cdkn2a_hd_prevalence"] == pytest.approx(22 / 40)


def test_export_refuses_inconsistent_sources():
    bad = _b_result()
    bad["mgmt_complete_case"]["B2"]["negative"]["events"] = 9
    with pytest.raises(io.IntegrationInputError, match="numerators"):
        ex.build_track_b(bad)
    counts, cov = _c_inputs()
    counts["c0_agreement_main_cohort"]["ascat3_vs_absolute"]["table"]["neither"] = 14
    with pytest.raises(io.IntegrationInputError, match="patient rows give"):
        ex.build_track_c(counts, cov)
    counts, cov = _c_inputs()
    cov["outcomes_read"] = True
    with pytest.raises(io.IntegrationInputError, match="outcomes were read"):
        ex.build_track_c(counts, cov)


def test_transport_quantiles_and_mgmt_route():
    rows = P.transport_pfp_quantiles(-1.0, 1)
    assert rows[0]["p_fp_q10_q50_q90"] == pytest.approx([0.26894] * 3, abs=1e-4)
    assert rows[2]["p_fp_q10_q50_q90"][0] < rows[1]["p_fp_q10_q50_q90"][0]
    route = P.mgmt_route_scenario({"methylated": {"numerator": 10, "denominator": 20},
                                   "unmethylated": {"numerator": 5, "denominator": 20}},
                                  {"hd": {"methylated": 10, "known": 40}, "no_hd": {"methylated": 20, "known": 40}}, 1)
    zero, _, full = route["k_by_association"]
    assert zero["k"] == pytest.approx(1.0) and zero["k_interval95"] == pytest.approx([1.0, 1.0])
    assert full["k"] == pytest.approx((0.25 * 0.5 + 0.75 * 0.25) / (0.5 * 0.5 + 0.5 * 0.25))
    assert full["k_interval95"][0] < full["k"] < full["k_interval95"][1]


def test_run_real_runs_every_grid_on_fixture_inputs(tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(P, "q3_simulation_cell", lambda *a: seen.append(a) or {"condition": a[4]})
    monkeypatch.setattr(P, "marginal_reference", lambda s: s.beta)
    _full_setup(tmp_path, b=_track_b())
    _tag(tmp_path)
    out = P.run_real(tmp_path, reps=2, track_a=FAKE_A)
    assert len(out["ademp"]) == 49 and len(out["q1_forward"]) == 144
    assert len(out["q1_scenarios"]) == 12 * 6 + 3 * 6 + 3 * 6
    assert len(seen) == 2 * 4 * 7
    assert all(a[-1].mgmt_prev_x0 == pytest.approx(30 / 65) for a in seen)  # Track C structure reaches Q3
    assert out["ademp"][0]["scenario"]["mgmt_prev_x0"] == pytest.approx(30 / 65)
    assert out["q2"]["run"] is False and out["transport"]["dersimonian_laird"]["k"] == 4
    json.dumps(out, default=P._json_default)
