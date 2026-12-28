"""Plumbing tests for the metastasis run. Made-up data only."""
import types

import numpy as np
import pytest

import track_b_mets_outline as m


@pytest.fixture
def out(tmp_path, monkeypatch):
    monkeypatch.setattr(m, "OUT", tmp_path / "out")
    monkeypatch.setattr(m, "EXPECT", {"spain_patients": (3, 3), "spain_scans": (6, 6), "yale_patients": (2, 2)})
    return tmp_path


def make(d, names):
    d.mkdir(exist_ok=True)
    for n in names:
        (d / n).touch()
    return d


@pytest.mark.parametrize("pid,seq", [("YG001", "T1CE"), ("YG_001", "POST"), ("7", "T1-Post"), ("a", "T1_GD")])
def test_index_names(out, pid, seq):
    sp = make(out / "s", [f"{p}_{k}_{e}.nii" for p in (11, 12, 13) for k in (1, 2) for e in ("img", "msk")])
    ya = make(out / "y", [f"{q}_2010-01-0{k}-08-30-00_{s}.nii.gz" for q in (pid, pid + "9") for k in (1, 2) for s in (seq, "FLAIR", "PRE", "T1", "T2")])
    m.index(types.SimpleNamespace(spain=sp, yale=ya))
    rows = m.load_index()
    yale = [r for r in rows if r["cohort"] == "yale"]
    assert len(rows) == 10 and len(yale) == 4 and all(seq in r["image"] for r in yale)
    assert {r["patient"] for r in yale} == {pid, pid + "9"}


def test_index_stops_on_wrong_count(out):
    sp = make(out / "s", ["11_1_img.nii", "11_1_msk.nii"])
    with pytest.raises(SystemExit, match="STOP"):
        m.index(types.SimpleNamespace(spain=sp, yale=make(out / "y", [])))


def rec(i, tool, human, matched=None):
    return {"patient": str(i // 3), "scan": f"{i // 3}_{i}", "tool_mm3": tool, "human_mm3": human,
            "matched_mm3": tool if matched is None else matched, "dice": 0.9}


def test_gate_verdicts():
    good = [rec(i, 1000.0, 1050.0) for i in range(30)]
    assert m.gate(good, 30)["verdict"] == "PASS"
    assert m.gate(good, 40)["verdict"] == "FAIL"
    assert m.gate([rec(i, 3000.0, 1050.0) for i in range(30)], 30)["verdict"] == "FAIL"
    assert m.gate([rec(i, 3000.0, 1050.0, 1000.0) for i in range(30)], 30)["verdict"] == "INCONCLUSIVE"


def test_measure_counts_only_touching_lesions_as_matched():
    seg = np.zeros((20, 20, 20), "uint8")
    seg[2:5, 2:5, 2:5] = 2
    seg[12:15, 12:15, 12:15] = 2
    human = np.zeros(seg.shape, bool)
    human[2:5, 2:5, 2:5] = True
    r = m.measure(seg, human, 27.0)
    assert r["tool_mm3"] == 54 and r["matched_mm3"] == 27 and r["lesions"] == [27, 27]
    assert m.measure(np.zeros_like(seg), human, 27.0)["matched_mm3"] == 0


def test_split_is_fixed_and_near_forty_percent():
    s = [m.split_of(f"P{i}") for i in range(5000)]
    assert s == [m.split_of(f"P{i}") for i in range(5000)]
    assert abs(s.count("dev") / 5000 - 0.40) < 0.03
