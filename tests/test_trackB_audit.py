"""Tests for src/trackB_audit.py and src/trackB_label_lookup.json. Synthetic data only.

No test reads data/external/burdenko_clinical.csv: every real-mode call uses a tmp root.
"""
import json
import math

import numpy as np
import pandas as pd
import pytest

from src import trackB_audit as A

LOOKUP = A.load_lookup()

# Hand-written expectation, independent of the regexes: (first_named, any_match, first_named_D_as_P, any_match_D_as_P)
EXPECTED = {
    "response": ("X", "X", "X", "X"),
    "stable": ("X", "X", "X", "X"),
    "progression": ("P", "P", "P", "P"),
    "pseudo progression": ("Ps", "Ps", "Ps", "Ps"),
    "distant progression": ("D", "D", "P", "P"),
    "response, pseudo progression": ("X", "Ps", "X", "Ps"),
    "response, distant progression": ("X", "D", "X", "P"),
    "stable, distant progression": ("X", "D", "X", "P"),
    "": ("U", "U", "U", "U"),
}
KEYS = ("first_named", "any_match", "first_named_D_as_P", "any_match_D_as_P")


# ---------------------------------------------------------------- vocabulary: one test per value
@pytest.mark.parametrize("value", A.VOCABULARY)
def test_vocabulary_value_maps_as_frozen(value):
    raw = json.loads(A.LOOKUP_PATH.read_text(encoding="utf-8"))["values"][value]
    for key, expected in zip(KEYS, EXPECTED[value]):
        assert LOOKUP[value][key] == expected
        assert raw[key]["category"] == expected
        flags = raw[key]["flags"]
        assert flags["S"] == int(flags["P"] or flags["Ps"])
        assert sum(flags[c] for c in ("P", "Ps", "X", "D", "U")) == 1


def test_expected_table_covers_exactly_the_vocabulary():
    assert set(EXPECTED) == set(A.VOCABULARY) and len(A.VOCABULARY) == 9


def test_lookup_rejects_tampered_entry(tmp_path):
    data = json.loads(A.LOOKUP_PATH.read_text(encoding="utf-8"))
    data["values"]["response, pseudo progression"]["any_match"]["category"] = "X"
    p = tmp_path / "lk.json"
    p.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="disagrees"):
        A.load_lookup(p)


def test_lookup_rejects_missing_vocabulary_value(tmp_path):
    data = json.loads(A.LOOKUP_PATH.read_text(encoding="utf-8"))
    del data["values"]["stable"]
    p = tmp_path / "lk.json"
    p.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="vocabulary"):
        A.load_lookup(p)


# ---------------------------------------------------------------- regexes and normalization
def test_prog_regex_excludes_pseudo():
    assert A.PROG_RE.search("progression")
    assert A.PROG_RE.search("distant progression")
    assert not A.PROG_RE.search("pseudo progression")
    assert not A.PROG_RE.search("pseudoprogression")
    assert not A.PROG_RE.search("progressions")


def test_dist_psp_nonprog_regexes():
    assert A.DIST_RE.search("stable, distant progression")
    assert not A.DIST_RE.search("progression")
    assert A.PSP_RE.search("response, pseudo progression")
    assert not A.PSP_RE.search("progression")
    assert A.NONPROG_RE.search("stable") and A.NONPROG_RE.search("response")
    assert not A.NONPROG_RE.search("responsive") and not A.NONPROG_RE.search("unstable")


def test_flag_table_rules():
    assert A.regex_flags("progression") == {"P": 1, "Ps": 0, "S": 1, "X": 0, "D": 0, "U": 0}
    assert A.regex_flags("distant progression") == {"P": 0, "Ps": 0, "S": 0, "X": 0, "D": 1, "U": 0}
    assert A.regex_flags("response, pseudo progression") == {"P": 0, "Ps": 1, "S": 1, "X": 0, "D": 0, "U": 0}
    assert A.regex_flags("stable, distant progression")["X"] == 0  # PROG matches, so not X
    assert A.regex_flags("pseudoprogression")["U"] == 1


def test_normalization():
    assert A.normalize_label("  Pseudo \t  PROGRESSION ") == "pseudo progression"
    assert A.normalize_label(None) == "" and A.normalize_label(float("nan")) == ""


def test_unknown_value_is_U_under_every_rule():
    for rule in A.ALL_RULES:
        assert A.classify("pseudoprogression", LOOKUP, rule) == "U"
        assert A.classify("progressive disease", LOOKUP, rule) == "U"
        assert A.classify("Progression ", LOOKUP, rule) == "P"


def test_rule_grid_is_full_factorial_with_one_primary():
    assert len(A.ALL_RULES) == 8 and len(set(A.ALL_RULES)) == 8
    assert sum(r == A.PRIMARY_RULE for r in A.ALL_RULES) == 1
    assert A.PRIMARY_RULE.rule_id == "first_named|D_separate|U_skipped"


# ---------------------------------------------------------------- section 4 sequence tests
def seq(cats, u_mode="U_skipped", death_day=None):
    return A.sequence_outcome(cats, [10 * (i + 1) for i in range(len(cats))], death_day, u_mode)


def test_seq_P_X_is_event():
    o = seq(["P", "X"])
    assert o["b1_in_denominator"] and o["b1_event"] and o["next_category"] == "X"


def test_seq_P_P_X_is_not_event():
    o = seq(["P", "P", "X"])
    assert o["b1_in_denominator"] and not o["b1_event"] and o["next_category"] == "P"


def test_seq_P_U_X_is_event_next_labelled_visit():
    o = seq(["P", "U", "X"])
    assert o["b1_in_denominator"] and o["b1_event"] and o["days_to_next"] == 20


def test_seq_P_U_X_under_U_nonevent_is_not_event():
    o = seq(["P", "U", "X"], u_mode="U_nonevent")
    assert o["b1_in_denominator"] and not o["b1_event"] and o["next_category"] == "U"


def test_seq_P_only_not_in_denominator():
    o = seq(["P"])
    assert o["has_first_p"] and not o["b1_in_denominator"] and o["composite"] == "no_later_visit"


def test_seq_P_U_only_not_in_denominator_when_U_skipped():
    assert not seq(["P", "U"])["b1_in_denominator"]
    assert seq(["P", "U"], u_mode="U_nonevent")["b1_in_denominator"]


def test_seq_first_P_is_the_anchor():
    o = seq(["X", "Ps", "P", "X"])
    assert o["first_p_day"] == 30 and o["b1_event"]


def test_seq_sustained():
    assert seq(["P", "X", "X"])["sustained_event"]
    assert not seq(["P", "X", "P"])["sustained_event"]
    o = seq(["P", "X"])
    assert not o["sustained_in_denominator"]


def test_seq_b2_first_suspicious_visit():
    assert seq(["X", "Ps", "P"])["b2_event"]
    o = seq(["P", "Ps"])
    assert o["b2_in_denominator"] and not o["b2_event"]
    assert not seq(["X", "D", "U"])["b2_in_denominator"]


def test_seq_composite_death_before_later_visit():
    assert seq(["P"], death_day=15)["composite"] == "death_before_later_visit"
    assert seq(["P", "X"], death_day=25)["composite"] == "X"
    o = seq(["P", "X"], death_day=15)
    assert o["composite"] == "death_before_later_visit" and o["later_visit_after_death"]
    assert seq(["X", "P"], death_day=5)["death_before_first_p"]


def test_seq_rejects_bad_input():
    with pytest.raises(ValueError):
        A.sequence_outcome(["P", "Q"], [1, 2])
    with pytest.raises(ValueError):
        A.sequence_outcome(["P", "X"], [5, 2])
    with pytest.raises(ValueError):
        A.sequence_outcome(["P"], [1], u_mode="bogus")


def test_distant_progression_enters_B1_only_under_D_as_P():
    df = _frame([[("distant progression", 20), ("stable", 100)]])
    patients, _ = A.parse_frame(df)
    prim = A.analyse_rule(patients, LOOKUP, A.PRIMARY_RULE)
    dap = A.analyse_rule(patients, LOOKUP, A.Rule("first_named", True, "U_skipped"))
    assert prim["B1"]["n"] == 0 and dap["B1"]["n"] == 1 and dap["B1"]["x"] == 1


def test_compound_label_differs_between_first_named_and_any_match():
    df = _frame([[("progression", 20), ("response, pseudo progression", 100)]])
    patients, _ = A.parse_frame(df)
    assert A.analyse_rule(patients, LOOKUP, A.PRIMARY_RULE)["B1"]["x"] == 1
    assert A.analyse_rule(patients, LOOKUP, A.Rule("any_match", False, "U_skipped"))["B1"]["x"] == 0


def test_transition_pairs():
    assert A.transition_pairs(["P", "U", "X"], True) == [("P", "X")]
    assert A.transition_pairs(["P", "U", "X"], False) == [("P", "U"), ("U", "X")]


# ---------------------------------------------------------------- intervals against known values
def test_clopper_pearson_0_of_10():
    lo, hi = A.clopper_pearson(0, 10)
    assert lo == 0.0 and hi == pytest.approx(1 - 0.025 ** 0.1, abs=1e-9)
    assert hi == pytest.approx(0.30850, abs=1e-5)


def test_clopper_pearson_10_of_10():
    lo, hi = A.clopper_pearson(10, 10)
    assert hi == 1.0 and lo == pytest.approx(0.025 ** 0.1, abs=1e-9)


def test_clopper_pearson_5_of_10():
    lo, hi = A.clopper_pearson(5, 10)
    assert lo == pytest.approx(0.18709, abs=1e-5) and hi == pytest.approx(0.81291, abs=1e-5)
    assert lo + hi == pytest.approx(1.0, abs=1e-12)


def test_clopper_pearson_1_of_10():
    lo, hi = A.clopper_pearson(1, 10)
    assert lo == pytest.approx(0.00253, abs=1e-5) and hi == pytest.approx(0.44502, abs=1e-5)


def test_clopper_pearson_rejects_bad_counts():
    for x, n in ((1, 0), (-1, 5), (6, 5)):
        with pytest.raises(ValueError):
            A.clopper_pearson(x, n)


def test_wilson_0_of_10():
    lo, hi = A.wilson(0, 10)
    assert lo == 0.0 and hi == pytest.approx(0.2775, abs=1e-4)


# Newcombe RG. Stat Med 1998;17:873-890, Table II, method 10 (hybrid score, no CC).
@pytest.mark.parametrize("x1,n1,x2,n2,lo,hi", [
    (56, 70, 48, 80, 0.0524, 0.3339),
    (9, 10, 3, 10, 0.1705, 0.8090),
    (5, 56, 0, 29, -0.0381, 0.1926),
    (0, 10, 0, 20, -0.1611, 0.2775),
    (0, 10, 0, 10, -0.2775, 0.2775),
    (10, 10, 0, 20, 0.6791, 1.0000),
    (10, 10, 0, 10, 0.6075, 1.0000),
])
def test_newcombe_hybrid_matches_newcombe_1998(x1, n1, x2, n2, lo, hi):
    d, l, h = A.newcombe_hybrid_diff(x1, n1, x2, n2)
    assert d == pytest.approx(x1 / n1 - x2 / n2)
    assert l == pytest.approx(lo, abs=1e-4) and h == pytest.approx(hi, abs=1e-4)


def test_proportion_zero_denominator():
    assert A.proportion(0, 0)["estimate"] is None


# ---------------------------------------------------------------- Aalen-Johansen
def test_aj_without_censoring_equals_empirical_share():
    t = [10, 20, 30, 100, 50]
    k = [1, 2, 1, 1, 2]
    assert A.aalen_johansen_cif(t, k, 84) == pytest.approx(2 / 5)


def test_aj_with_censoring_hand_computed():
    # t=10 event (5 at risk) -> 0.2; t=20 censored; t=30 event (3 at risk): S=0.8 -> +0.8/3
    t = [10, 20, 30, 40, 50]
    k = [1, 0, 1, 2, 0]
    assert A.aalen_johansen_cif(t, k, 84) == pytest.approx(0.2 + 0.8 / 3)


# ---------------------------------------------------------------- bootstrap
def _counts():
    cats = [["P", "X", "P"], ["P", "P"], ["X", "Ps", "X"], ["P", "U", "X"], ["D", "X"]]
    return cats, A.per_patient_transition_counts(cats, A.LABELLED_STATES, True)


def test_bootstrap_reproducible_with_seed():
    _, c = _counts()
    a = A.bootstrap_row_proportions(c, 200, A.SEED)
    b = A.bootstrap_row_proportions(c, 200, A.SEED)
    assert a.shape == (200, 4, 4)
    np.testing.assert_array_equal(a, b)
    assert not np.array_equal(np.nan_to_num(a), np.nan_to_num(A.bootstrap_row_proportions(c, 200, A.SEED + 1)))


def test_bootstrap_rows_sum_to_one_or_nan():
    _, c = _counts()
    a = A.bootstrap_row_proportions(c, 100, A.SEED)
    sums = np.nansum(a, axis=2)
    defined = ~np.all(np.isnan(a), axis=2)
    np.testing.assert_allclose(sums[defined], 1.0)


def test_transition_table_counts_and_seed():
    cats, _ = _counts()
    t = A.transition_table(cats, True, n_boot=100, seed=A.SEED)
    # P->X from patients 1 and 4 (U skipped), P->P from patient 2
    assert t["rows"]["P"]["to"]["X"]["count"] == 2 and t["rows"]["P"]["to"]["P"]["count"] == 1
    assert t["rows"]["P"]["row_total"] == 3 and t["rows"]["X"]["row_total"] == 2
    assert t["bootstrap"] == {"B": 100, "seed": A.SEED, "unit": "patient", "interval": "percentile 2.5/97.5"}
    assert A.transition_table(cats, True, n_boot=100, seed=A.SEED) == t


# ---------------------------------------------------------------- sentences
def _p(x, n):
    r = A.proportion(x, n)
    r["below_section7_minimum"] = n < A.B2_MIN_DENOMINATOR
    return r


def test_use_threshold_cases():
    assert A.use_threshold_sentence(A.proportion(0, 80))["case"] == "rare"
    assert A.use_threshold_sentence(A.proportion(12, 60))["case"] == "material"
    assert A.use_threshold_sentence(A.proportion(3, 60))["case"] == "indistinguishable"
    assert "20.0%" in A.use_threshold_sentence(A.proportion(12, 60))["sentence"]


def test_use_threshold_rare_branch_needs_zero_events_and_n_at_least_72():
    # Clopper-Pearson upper bound for 0/n is 1 - 0.025**(1/n); it drops below 0.05 only at n >= 72.
    assert A.use_threshold_sentence(A.proportion(0, 72))["case"] == "rare"
    assert A.use_threshold_sentence(A.proportion(0, 71))["case"] == "indistinguishable"
    assert A.use_threshold_sentence(A.proportion(1, 83))["case"] == "indistinguishable"


def test_b2_comparison_cases():
    assert A.b2_comparison(_p(40, 60))["case"] == "a_above_0.40"
    assert A.b2_comparison(_p(1, 60))["case"] == "b_below_0.114"
    assert A.b2_comparison(_p(7, 60))["case"] == "c_contains_0.114_below_0.30"
    assert A.b2_comparison(_p(3, 15))["case"] == "d_contains_0.114_reaches_0.30"
    assert A.b2_comparison(_p(400, 2000))["case"] == "e_between_0.114_and_0.30"
    assert A.b2_comparison(_p(20, 60))["case"] == "f_above_0.114_reaches_0.30"
    assert A.b2_comparison(_p(400, 2000))["sentence"] == "Above Radbruch 2015 but below RANO 2.0's upper range."


def _rows_matching(lo, hi):
    """Plan loop 5 section 9 rows written as independent predicates (no ordering)."""
    rows = {
        "a_above_0.40": lo > 0.40,
        "b_below_0.114": hi < 0.114,
        "c_contains_0.114_below_0.30": lo <= 0.114 <= hi and hi < 0.30,
        "d_contains_0.114_reaches_0.30": lo <= 0.114 and hi >= 0.30,
        "e_between_0.114_and_0.30": lo > 0.114 and hi < 0.30,
        "f_above_0.114_reaches_0.30": lo > 0.114 and hi >= 0.30 and lo <= 0.40,
    }
    return [k for k, v in rows.items() if v]


def test_b2_rows_are_exhaustive_and_exclusive_on_random_cis():
    rng = np.random.default_rng(20261214)
    edges = [0.0, 0.114, 0.30, 0.40, 1.0]
    pairs = [tuple(sorted(rng.uniform(0, 1, 2))) for _ in range(20000)]
    pairs += [(a, b) for a in edges for b in edges if a <= b]  # boundary values
    for lo, hi in pairs:
        hit = _rows_matching(lo, hi)
        assert len(hit) == 1, (lo, hi, hit)
        assert A.b2_comparison_row(lo, hi)[0] == hit[0]


def test_b2_rows_on_real_clopper_pearson_intervals():
    for n in range(1, 120):
        for x in range(n + 1):
            lo, hi = A.clopper_pearson(x, n)
            assert A.b2_comparison_row(lo, hi)[0] == _rows_matching(lo, hi)[0]


def test_b2_row_rejects_invalid_ci():
    with pytest.raises(ValueError):
        A.b2_comparison_row(0.5, 0.2)


def test_b2_below_minimum_is_counts_only():
    r = A.b2_comparison(_p(3, 15))
    assert not r["reportable"] and "counts only" in r["reported_instead"]


def test_headline_sentence_provenance():
    b1, b2 = A.proportion(10, 50), A.proportion(5, 40)
    s = A.headline_sentence(b1, b2, "later_or_no_reply")
    assert s.startswith("In this public benchmark, 20.0%") and s.endswith("not clinical rates.")
    assert "undocumented" not in A.headline_sentence(b1, b2, "at_each_visit")


# ---------------------------------------------------------------- parsing on a synthetic frame
def _frame(patients, idh="negative", rt="01/01/16", death=""):
    """patients: list of [(label, day_after_RT), ...]."""
    rows = []
    for i, visits in enumerate(patients):
        row = {c: "" for c in A.REAL_HEADER}
        row.update({A.ID_COL: f"T{i}", A.IDH_COL: idh, A.RT_END_COL: rt, A.DEATH_COL: death})
        base = pd.Timestamp(2016, 1, 1)
        for k, (lab, day) in enumerate(visits, start=1):
            suffix = A.REAL_HEADER[4 + k][len("Response_"):]
            row["Response_" + suffix] = lab
            row["Anonym" + suffix] = (base + pd.Timedelta(days=day)).strftime(A.DATE_FORMAT) if day is not None else ""
        rows.append(row)
    return pd.DataFrame(rows, columns=list(A.REAL_HEADER))


def test_parse_population_rule():
    ok = _frame([[("progression", 20)]])
    assert A.parse_frame(ok)[1]["n_population"] == 1
    assert A.parse_frame(_frame([[("progression", 20)]], idh="positive"))[1]["n_population"] == 0
    assert A.parse_frame(_frame([[("progression", 20)]], rt=""))[1]["n_population"] == 0
    assert A.parse_frame(_frame([[("progression", -5)]]))[1]["n_population"] == 0


def test_parse_drops_pre_RT_and_undated_visits_and_sorts():
    df = _frame([[("stable", -3), ("progression", 90), ("stable", None), ("response", 40)]])
    patients, dq = A.parse_frame(df)
    assert [v.day for v in patients[0].visits] == [40, 90]
    assert dq["visits_on_or_before_RT_end"] == 1 and dq["visits_label_without_parseable_date"] == 1
    assert dq["patients_visit_columns_out_of_date_order"] == 1


def test_parse_death_date_format_and_unparseable_count():
    patients, dq = A.parse_frame(_frame([[("progression", 20)]], death="03/01/16"))
    assert patients[0].death_day == 60 and dq["death_value_unparseable"] == 0
    patients, dq = A.parse_frame(_frame([[("progression", 20)]], death="2016-03-01"))
    assert patients[0].death_day is None and dq["death_value_unparseable"] == 1


def test_primary_composite_has_six_shares():
    df = A.generate_synthetic_frame(60, 5)
    patients, _ = A.parse_frame(df)
    comp = A.analyse_rule(patients, LOOKUP, A.PRIMARY_RULE)["composite_of_first_P_calls"]
    assert list(comp) == ["X", "P", "Ps", "D", "no_later_visit", "death_before_later_visit"]


def test_parse_counts_unknown_labels():
    _, dq = A.parse_frame(_frame([[("progressive", 20), ("stable", 60)]]))
    assert dq["post_RT_unknown_label_visits"] == 1 and dq["unknown_label_values"] == {"progressive": 1}


def test_run_audit_on_synthetic_frame_has_every_estimand():
    df = A.generate_synthetic_frame(120, 3)
    r = A.run_audit(df, LOOKUP, "later_or_no_reply", n_boot=50)
    for key in ("B1", "B1_sustained", "B1_by_timing", "B2", "composite_of_first_P_calls", "visit_process_check",
                "transition_tables_primary_rule", "sensitivity_table", "headline_range", "use_threshold_section2",
                "b2_comparison_section9", "headline_section8", "mgmt_complete_case", "exploratory_cif"):
        assert key in r
    assert len(r["sensitivity_table"]) == 8
    comp = r["composite_of_first_P_calls"]
    assert sum(v["x"] for v in comp.values()) == r["B1"]["n_first_p_calls"]
    assert r["B1"]["n"] + r["B1"]["n_first_p_without_later_visit_in_rule_excluded"] == r["B1"]["n_first_p_calls"]
    hr = r["headline_range"]["B1"]
    assert hr["min"] <= r["B1"]["estimate"] <= hr["max"]
    full = r["secondary_range_full_factorial"]["B1"]
    assert hr["n_rules"] == 4 and full["n_rules"] == 8
    assert full["min"] <= hr["min"] and hr["max"] <= full["max"]
    assert sum(row["in_headline_range"] for row in r["sensitivity_table"]) == 4


def test_one_switch_rules_differ_from_primary_in_exactly_one_switch():
    p = A.PRIMARY_RULE
    assert A.ONE_SWITCH_RULES[0] == p and len(set(A.ONE_SWITCH_RULES)) == 4
    for r in A.ONE_SWITCH_RULES[1:]:
        assert (r.naming != p.naming) + (r.d_as_p != p.d_as_p) + (r.u_mode != p.u_mode) == 1
    assert A.PRIMARY_RULE.naming == "first_named"


# ---------------------------------------------------------------- refusal guards
def _lock(path, url="https://osf.io/abcd1/", lookup_hash=None, script_hash=None, plan_hash=None):
    lines = ["# lock"]
    if url is not None:
        lines.append(f"REGISTRATION_URL: {url}")
    lines.append(f"LOOKUP_SHA256: {lookup_hash or A.sha256_lf(A.LOOKUP_PATH)}")
    lines.append(f"AUDIT_SCRIPT_SHA256: {script_hash or A.sha256_lf(A.SCRIPT_PATH)}")
    if plan_hash != "omit":
        lines.append(f"PLAN_SHA256: {plan_hash or A.sha256_lf(A.PLAN_PATH)}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _real_root(tmp_path, n=150):
    (tmp_path / "paper").mkdir()
    (tmp_path / "data" / "external").mkdir(parents=True)
    A.generate_synthetic_frame(n, 11).to_csv(tmp_path / "data" / "external" / "burdenko_clinical.csv", index=False)
    return tmp_path


def test_gate_missing_lock(tmp_path):
    with pytest.raises(A.GateError, match="lock file missing"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")


def test_gate_lock_without_registration_url(tmp_path):
    _lock(tmp_path / "lock.md", url=None)
    (tmp_path / "exp.md").write_text("seen nothing")
    with pytest.raises(A.GateError, match="REGISTRATION_URL"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")


def test_gate_registration_url_must_be_http(tmp_path):
    _lock(tmp_path / "lock.md", url="TBD")
    (tmp_path / "exp.md").write_text("seen nothing")
    with pytest.raises(A.GateError, match="REGISTRATION_URL"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")


def test_gate_missing_or_empty_exposure_note(tmp_path):
    _lock(tmp_path / "lock.md")
    with pytest.raises(A.GateError, match="exposure note"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")
    (tmp_path / "exp.md").write_text("  \n")
    with pytest.raises(A.GateError, match="exposure note"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")


def test_gate_hash_mismatch(tmp_path):
    (tmp_path / "exp.md").write_text("seen nothing")
    _lock(tmp_path / "lock.md", lookup_hash="0" * 64)
    with pytest.raises(A.GateError, match="LOOKUP_SHA256"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")
    _lock(tmp_path / "lock.md", script_hash="f" * 64)
    with pytest.raises(A.GateError, match="AUDIT_SCRIPT_SHA256"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")
    _lock(tmp_path / "lock.md", plan_hash="a" * 64)
    with pytest.raises(A.GateError, match="PLAN_SHA256"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")
    _lock(tmp_path / "lock.md", plan_hash="omit")
    with pytest.raises(A.GateError, match="PLAN_SHA256"):
        A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")


def test_gate_uses_loop5_plan():
    assert A.PLAN_PATH.name == "trackB_plan_loop5_2026-12-14.md" and A.PLAN_PATH.is_file()


def test_gate_passes_with_everything(tmp_path):
    _lock(tmp_path / "lock.md")
    (tmp_path / "exp.md").write_text("seen nothing")
    g = A.check_real_mode_gates(tmp_path / "lock.md", tmp_path / "exp.md")
    assert g["registration_url"] == "https://osf.io/abcd1/"


def test_sha256_lf_ignores_line_endings(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    a.write_bytes(b"x\ny\n")
    b.write_bytes(b"x\r\ny\r\n")
    assert A.sha256_lf(a) == A.sha256_lf(b)


def test_main_real_mode_refuses_without_lock_and_writes_nothing(tmp_path):
    root = _real_root(tmp_path)
    assert A.main([], root=root) == 2
    assert not (root / "output").exists()


def test_main_real_mode_refuses_out_override(tmp_path):
    root = _real_root(tmp_path)
    assert A.main(["--out", str(tmp_path / "x.json")], root=root) == 2


def _gated_root(tmp_path):
    root = _real_root(tmp_path)
    _lock(root / "paper" / A.LOCK_NAME)
    (root / "paper" / A.EXPOSURE_NAME).write_text("no PsP tally seen", encoding="utf-8")
    return root


def test_main_real_full_run_refuses_before_denominators_step(tmp_path):
    root = _gated_root(tmp_path)
    assert A.main([], root=root) == 2
    assert not (root / "output" / A.REAL_OUTPUT_NAME).exists()


def test_main_real_denominators_file_has_no_numerators(tmp_path):
    root = _gated_root(tmp_path)
    assert A.main(["--denominators-only"], root=root) == 0
    text = (root / "output" / A.DENOM_OUTPUT_NAME).read_text(encoding="utf-8")
    data = json.loads(text)
    assert data["counts_only"] and len(data["denominators"]) == 8
    for forbidden in ('"x"', '"estimate"', "ci95", "sentence"):
        assert forbidden not in text
    assert A.main(["--denominators-only"], root=root) == 2  # no overwrite


def test_main_real_mode_runs_once_then_refuses_overwrite(tmp_path):
    root = _gated_root(tmp_path)
    assert A.main(["--denominators-only"], root=root) == 0
    assert A.main([], root=root) == 0
    out = root / "output" / A.REAL_OUTPUT_NAME
    first = out.read_bytes()
    data = json.loads(first)
    assert data["mode"] == "REAL" and data["registration_url"] == "https://osf.io/abcd1/"
    denom = json.loads((root / "output" / A.DENOM_OUTPUT_NAME).read_text(encoding="utf-8"))
    prim = next(r for r in denom["denominators"] if r["is_primary"])
    assert prim["B1_denominator"] == data["B1"]["n"] and prim["B2_denominator"] == data["B2"]["n"]
    assert A.main([], root=root) == 2
    assert out.read_bytes() == first


def test_main_synthetic_end_to_end_and_no_overwrite(tmp_path):
    out = tmp_path / "syn.json"
    assert A.main(["--synthetic", "--n-patients", "60", "--out", str(out)], root=tmp_path) == 0
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["mode"] == "SYNTHETIC" and data["B1"]["n"] >= 0
    assert A.main(["--synthetic", "--n-patients", "60", "--out", str(out)], root=tmp_path) == 2


def test_write_json_once_never_overwrites(tmp_path):
    p = tmp_path / "o.json"
    A.write_json_once(p, {"a": 1, "nan": float("nan"), "_hidden": 2})
    assert json.loads(p.read_text()) == {"a": 1, "nan": None}
    with pytest.raises(FileExistsError):
        A.write_json_once(p, {"a": 2})
