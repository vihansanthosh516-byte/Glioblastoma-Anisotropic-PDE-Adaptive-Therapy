"""Track B label-quality audit of Burdenko-GBM-Progression (plan loop 5, 2026-12-14).

Implements every estimand of paper/trackB_plan_loop5_2026-12-14.md sections 5-6:
B1, B1-sustained, B1 by timing, B2, the composite shares, the visit-process check,
the visit-to-visit transition tables with a patient-level bootstrap, exact
(Clopper-Pearson) and Newcombe hybrid-score intervals, the headline range across all
pre-specified label rules, the section-2 use-threshold sentence, the section-8 headline
sentence and the section-9 B2 comparison sentence.

Real mode reads data/external/burdenko_clinical.csv and REFUSES to run unless
  * paper/trackB_lock_2026-12-13.md exists and holds a line
    'REGISTRATION_URL: http(s)://...', plus 'LOOKUP_SHA256: <hex>', 'AUDIT_SCRIPT_SHA256: <hex>' and
    'PLAN_SHA256: <hex>' lines that match the frozen lookup, this script and the loop-5 plan
    (line endings normalised to LF before hashing), and
  * paper/trackB_exposure_note_2026-12-13.md exists and is non-empty, and
  * the fixed real output file does not exist yet (the audit is run once), and
  * for the full run, the denominators-only file (plan section 15 step 7) already exists.
--synthetic generates fake patients with the real column layout and runs the same
code end to end. No label cell is read before the gates pass.

Usage:
  python src/trackB_audit.py --synthetic [--denominators-only] [--n-patients 180] [--synthetic-seed 7] [--out PATH]
  python src/trackB_audit.py --denominators-only          # real, step 7a: counts only
  python src/trackB_audit.py [--provenance later_or_no_reply|at_each_visit]   # real, step 7b: run once
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path as _Path
from typing import Any, Iterable, Optional, Sequence

import numpy as np
import pandas as pd
from scipy.stats import beta as _beta
from scipy.stats import norm as _norm

SCRIPT_PATH = _Path(__file__).resolve()
PROJECT_ROOT = SCRIPT_PATH.parent.parent
LOOKUP_PATH = SCRIPT_PATH.parent / "trackB_label_lookup.json"
PLAN_PATH = PROJECT_ROOT / "paper" / "trackB_plan_loop5_2026-12-14.md"

# ---------------------------------------------------------------- fixed plan constants
SEED = 20261213
N_BOOT = 2000
ALPHA = 0.05
WINDOW_DAYS = 84                 # section 5, B1 by timing
TIMING_MIN_STRATUM = 20          # section 5, Newcombe difference only if each stratum >= 20
CIF_TRIGGER_N = 60               # section 6, exploratory Aalen-Johansen trigger
B2_MIN_DENOMINATOR = 30          # section 7
USE_UPPER_RARE = 0.05            # section 2
USE_POINT_MATERIAL = 0.10        # section 2
RADBRUCH_2015 = 0.114            # section 9 primary comparator (9/79)
RANO2_UPPER = 0.30               # section 9 secondary comparator
DEFINITION_DOUBT = 0.40          # section 9
VISIT_RATIO_FLAG = 1.5           # section 5 visit-process check
D_POPULATION_MEDIAN_GAP = 77.5   # [D] output/trackB_dates_only_prelock_2026-12-13.json
D_N_PRIMARY = 100                # [D]

VOCABULARY = (
    "response", "stable", "progression", "pseudo progression", "distant progression",
    "response, pseudo progression", "response, distant progression",
    "stable, distant progression", "",
)
CATEGORIES = ("X", "P", "Ps", "D", "U")
LABELLED_STATES = ("X", "P", "Ps", "D")
FLAG_NAMES = ("P", "Ps", "S", "X", "D", "U")
NAMINGS = ("first_named", "any_match")
U_MODES = ("U_skipped", "U_nonevent")
PROVENANCE_CHOICES = ("later_or_no_reply", "at_each_visit")

PROG_RE = re.compile(r"(?<!pseudo )\bprogression\b")
DIST_RE = re.compile(r"\bdistant progression\b")
PSP_RE = re.compile(r"\bpseudo progression\b")
NONPROG_RE = re.compile(r"\b(stable|response)\b")

LOCK_NAME = "trackB_lock_2026-12-13.md"
EXPOSURE_NAME = "trackB_exposure_note_2026-12-13.md"
REAL_OUTPUT_NAME = "trackB_audit_result_2026-12-13.json"
DENOM_OUTPUT_NAME = "trackB_audit_denominators_2026-12-13.json"
REGISTRATION_RE = re.compile(r"^REGISTRATION_URL:[ \t]*(https?://\S+)[ \t]*$", re.MULTILINE)
LOOKUP_HASH_RE = re.compile(r"^LOOKUP_SHA256:[ \t]*([0-9a-fA-F]{64})[ \t]*$", re.MULTILINE)
SCRIPT_HASH_RE = re.compile(r"^AUDIT_SCRIPT_SHA256:[ \t]*([0-9a-fA-F]{64})[ \t]*$", re.MULTILINE)
PLAN_HASH_RE = re.compile(r"^PLAN_SHA256:[ \t]*([0-9a-fA-F]{64})[ \t]*$", re.MULTILINE)

ID_COL = "AnonymPatientID"
RT_END_COL = "AnonymEnd of RT"
IDH_COL = "IDH1/2"
MGMT_COL = "MGMT"
DEATH_COL = "AnonymDeath"
DATE_FORMAT = "%m/%d/%y"
RESPONSE_COL_RE = re.compile(r"^Response_(\d+)(st|nd|rd|th)_fup$")
# Column layout of the real CSV (header row only was read to write this list).
REAL_HEADER = (
    "AnonymPatientID", "AnonymStudyDate", "Sex", "IDH1/2", "MGMT",
    *[f"Response_{k}{s}_fup" for k, s in zip(range(1, 11), ("st", "nd", "rd") + ("th",) * 7)],
    "AnonymDate of surgery", "AnonymStart of RT", "AnonymEnd of RT", "AnonymDate of topometric MRI",
    *[f"Anonym{k}{s}_fup" for k, s in zip(range(1, 11), ("st", "nd", "rd") + ("th",) * 7)],
    "AnonymDeath", "AgeAtStudyDate",
)


class GateError(RuntimeError):
    """A real-mode precondition (registration, exposure note, hashes, no overwrite) failed."""


# ---------------------------------------------------------------- hashing
def sha256_lf(path: _Path) -> str:
    """SHA-256 of a text file with CRLF normalised to LF, so git autocrlf cannot change it."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def sha256_raw(path: _Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------- label mapping (section 4)
def normalize_label(raw: Any) -> str:
    if raw is None:
        return ""
    if isinstance(raw, float) and math.isnan(raw):
        return ""
    return re.sub(r"\s+", " ", str(raw).lower()).strip()


def regex_flags(text: str) -> dict[str, int]:
    """Section 4 flag table applied to an already-normalized string."""
    prog = PROG_RE.search(text) is not None
    dist = DIST_RE.search(text) is not None
    psp = PSP_RE.search(text) is not None
    nonprog = NONPROG_RE.search(text) is not None
    p = prog and not dist and not psp
    x = nonprog and not prog and not psp
    s = p or psp
    u = not (p or psp or x or dist)
    return {"P": int(p), "Ps": int(psp), "S": int(s), "X": int(x), "D": int(dist), "U": int(u)}


def category_from_flags(flags: dict[str, int]) -> str:
    for cat in ("Ps", "D", "P", "X"):
        if flags[cat]:
            return cat
    return "U"


def variant_key(naming: str, d_as_p: bool) -> str:
    if naming not in NAMINGS:
        raise ValueError(f"unknown naming rule {naming!r}")
    return naming + ("_D_as_P" if d_as_p else "")


def derive_entry(normalized: str, naming: str, d_as_p: bool) -> dict[str, Any]:
    """Regex-derived lookup entry: the generator the frozen lookup must agree with."""
    variant_key(naming, d_as_p)
    text = normalized.split(",")[0].strip() if naming == "first_named" else normalized
    flags = regex_flags(text)
    if d_as_p and flags["D"]:
        flags = dict(flags, P=1, D=0)
        flags["S"] = int(flags["P"] or flags["Ps"])
        flags["U"] = 0
    return {"category": category_from_flags(flags), "flags": flags}


def load_lookup(path: _Path = LOOKUP_PATH) -> dict[str, dict[str, str]]:
    """Load the frozen lookup; verify it covers exactly the 9 values and matches the regexes."""
    data = json.loads(path.read_text(encoding="utf-8"))
    values = data.get("values")
    if not isinstance(values, dict):
        raise ValueError("lookup has no 'values' object")
    if set(values) != set(VOCABULARY):
        raise ValueError(f"lookup vocabulary {sorted(values)} != expected {sorted(VOCABULARY)}")
    table: dict[str, dict[str, str]] = {}
    for value, entry in values.items():
        if normalize_label(value) != value:
            raise ValueError(f"lookup key {value!r} is not normalized")
        table[value] = {}
        for naming in NAMINGS:
            for d_as_p in (False, True):
                key = variant_key(naming, d_as_p)
                stored = entry.get(key)
                if not isinstance(stored, dict) or set(stored) != {"category", "flags"}:
                    raise ValueError(f"lookup entry {value!r}/{key} malformed")
                derived = derive_entry(value, naming, d_as_p)
                if stored["category"] != derived["category"] or stored["flags"] != derived["flags"]:
                    raise ValueError(f"lookup entry {value!r}/{key} = {stored} disagrees with regex {derived}")
                table[value][key] = stored["category"]
    return table


@dataclass(frozen=True)
class Rule:
    naming: str
    d_as_p: bool
    u_mode: str

    def __post_init__(self) -> None:
        if self.naming not in NAMINGS:
            raise ValueError(f"naming {self.naming!r}")
        if self.u_mode not in U_MODES:
            raise ValueError(f"u_mode {self.u_mode!r}")

    @property
    def rule_id(self) -> str:
        return f"{self.naming}|{'D_as_P' if self.d_as_p else 'D_separate'}|{self.u_mode}"

    @property
    def lookup_key(self) -> str:
        return variant_key(self.naming, self.d_as_p)


PRIMARY_RULE = Rule("first_named", False, "U_skipped")
# Full factorial of the three section-4 sensitivity switches (8 rules, primary included).
ALL_RULES = tuple(Rule(n, d, u) for n in NAMINGS for d in (False, True) for u in U_MODES)
# Headline-range rules (plan loop 5, decision 4): primary plus each single switch.
ONE_SWITCH_RULES = (
    PRIMARY_RULE,
    Rule("any_match", False, "U_skipped"),
    Rule("first_named", True, "U_skipped"),
    Rule("first_named", False, "U_nonevent"),
)


def classify(raw: Any, lookup: dict[str, dict[str, str]], rule: Rule) -> str:
    norm = normalize_label(raw)
    entry = lookup.get(norm)
    return "U" if entry is None else entry[rule.lookup_key]


# ---------------------------------------------------------------- interval estimators
def _check_counts(x: int, n: int) -> None:
    if not (isinstance(x, (int, np.integer)) and isinstance(n, (int, np.integer))):
        raise TypeError("counts must be integers")
    if n <= 0 or x < 0 or x > n:
        raise ValueError(f"invalid counts x={x}, n={n}")


def clopper_pearson(x: int, n: int, alpha: float = ALPHA) -> tuple[float, float]:
    _check_counts(x, n)
    lo = 0.0 if x == 0 else float(_beta.ppf(alpha / 2, x, n - x + 1))
    hi = 1.0 if x == n else float(_beta.ppf(1 - alpha / 2, x + 1, n - x))
    return lo, hi


def wilson(x: int, n: int, alpha: float = ALPHA) -> tuple[float, float]:
    """Wilson score interval without continuity correction (Newcombe 1998 method 3 input)."""
    _check_counts(x, n)
    z = float(_norm.ppf(1 - alpha / 2))
    p = x / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


def newcombe_hybrid_diff(x1: int, n1: int, x2: int, n2: int, alpha: float = ALPHA) -> tuple[float, float, float]:
    """Newcombe (1998) method 10: hybrid score CI for p1 - p2 (independent samples)."""
    l1, u1 = wilson(x1, n1, alpha)
    l2, u2 = wilson(x2, n2, alpha)
    p1, p2 = x1 / n1, x2 / n2
    d = p1 - p2
    lo = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return d, lo, hi


def proportion(x: int, n: int) -> dict[str, Any]:
    """x/n with Clopper-Pearson CI; estimate and CI are None when n == 0."""
    if n == 0:
        return {"x": 0, "n": 0, "estimate": None, "ci95_clopper_pearson": None}
    lo, hi = clopper_pearson(int(x), int(n))
    return {"x": int(x), "n": int(n), "estimate": x / n, "ci95_clopper_pearson": [lo, hi]}


def aalen_johansen_cif(times: Sequence[float], types: Sequence[int], horizon: float) -> float:
    """Cumulative incidence of type-1 events by `horizon` (0 = censored, 1 = event, 2 = competing).

    Events at a time are processed before censorings at the same time.
    """
    t = np.asarray(times, dtype=float)
    k = np.asarray(types, dtype=int)
    if t.shape != k.shape or t.ndim != 1:
        raise ValueError("times and types must be 1-D and the same length")
    if t.size == 0:
        raise ValueError("no subjects")
    if np.any(t < 0) or np.any(~np.isfinite(t)):
        raise ValueError("times must be finite and >= 0")
    if not set(np.unique(k)).issubset({0, 1, 2}):
        raise ValueError("types must be 0, 1 or 2")
    surv, cif = 1.0, 0.0
    for tt in np.unique(t[(k > 0) & (t <= horizon)]):
        at_risk = int(np.sum(t >= tt))
        d1 = int(np.sum((t == tt) & (k == 1)))
        d_all = int(np.sum((t == tt) & (k > 0)))
        cif += surv * d1 / at_risk
        surv *= 1 - d_all / at_risk
    return cif


# ---------------------------------------------------------------- per-patient sequence logic
def sequence_outcome(cats: Sequence[str], days: Sequence[int], death_day: Optional[int] = None,
                     u_mode: str = "U_skipped") -> dict[str, Any]:
    """Outcome of one patient's post-RT visits (sorted by day) under one rule.

    cats are categories (X, P, Ps, D, U); days are days after RT end.
    """
    if u_mode not in U_MODES:
        raise ValueError(f"u_mode {u_mode!r}")
    if len(cats) != len(days):
        raise ValueError("cats and days differ in length")
    bad = [c for c in cats if c not in CATEGORIES]
    if bad:
        raise ValueError(f"unknown categories {bad}")
    if any(b < a for a, b in zip(days, days[1:])):
        raise ValueError("visits must be sorted by day")
    out: dict[str, Any] = {
        "has_first_p": False, "first_p_day": None, "b1_in_denominator": False, "b1_event": False,
        "next_category": None, "days_to_next": None, "sustained_in_denominator": False,
        "sustained_event": False, "composite": None, "gap_to_next_any_visit": None,
        "b2_in_denominator": False, "b2_event": False, "first_s_day": None,
        "death_before_first_p": False, "later_visit_after_death": False,
        "cif_time": None, "cif_type": None,
    }
    s_idx = next((i for i, c in enumerate(cats) if c in ("P", "Ps")), None)
    if s_idx is not None:
        out["b2_in_denominator"] = True
        out["b2_event"] = cats[s_idx] == "Ps"
        out["first_s_day"] = int(days[s_idx])
    i = next((i for i, c in enumerate(cats) if c == "P"), None)
    if i is None:
        return out
    out["has_first_p"] = True
    out["first_p_day"] = int(days[i])
    if i + 1 < len(cats):
        out["gap_to_next_any_visit"] = int(days[i + 1] - days[i])
    later = [j for j in range(i + 1, len(cats)) if u_mode == "U_nonevent" or cats[j] != "U"]
    if later:
        j = later[0]
        out["b1_in_denominator"] = True
        out["next_category"] = cats[j]
        out["b1_event"] = cats[j] == "X"
        out["days_to_next"] = int(days[j] - days[i])
        if len(later) >= 2:
            out["sustained_in_denominator"] = True
            out["sustained_event"] = cats[later[0]] == "X" and cats[later[1]] == "X"
    died_after_call = death_day is not None and death_day >= days[i]
    if death_day is not None and death_day < days[i]:
        out["death_before_first_p"] = True
    if died_after_call and (not later or death_day < days[later[0]]):
        out["composite"] = "death_before_later_visit"
        if later:
            out["later_visit_after_death"] = True
    elif later:
        out["composite"] = cats[later[0]]
    else:
        out["composite"] = "no_later_visit"
    # Exploratory Aalen-Johansen inputs: time from the call; X = event, other labels/death = competing.
    if out["composite"] == "death_before_later_visit":
        out["cif_time"], out["cif_type"] = int(death_day - days[i]), 2
    elif later:
        out["cif_time"], out["cif_type"] = out["days_to_next"], (1 if out["b1_event"] else 2)
    else:
        out["cif_time"], out["cif_type"] = int(days[-1] - days[i]), 0
    return out


def transition_pairs(cats: Sequence[str], labelled_only: bool) -> list[tuple[str, str]]:
    seq = [c for c in cats if c != "U"] if labelled_only else list(cats)
    return list(zip(seq, seq[1:]))


# ---------------------------------------------------------------- data parsing
@dataclass(frozen=True)
class Visit:
    k: int
    day: int
    raw_label: str


@dataclass(frozen=True)
class Patient:
    pid: str
    visits: tuple[Visit, ...]
    death_day: Optional[int]
    mgmt: str


def _pdate(s: pd.Series) -> pd.Series:
    return pd.to_datetime(s, format=DATE_FORMAT, errors="coerce")


def visit_columns(columns: Iterable[str]) -> list[tuple[int, str, str]]:
    """[(k, response_col, date_col)] paired by ordinal; raises if a date column is missing."""
    cols = list(columns)
    pairs = []
    for c in cols:
        m = RESPONSE_COL_RE.match(c)
        if m:
            date_col = "Anonym" + c[len("Response_"):]
            if date_col not in cols:
                raise ValueError(f"no date column {date_col!r} for {c!r}")
            pairs.append((int(m.group(1)), c, date_col))
    if not pairs:
        raise ValueError("no Response_*_fup columns")
    return sorted(pairs)


def parse_frame(df: pd.DataFrame) -> tuple[list[Patient], dict[str, Any]]:
    """Apply the population rule (plan section 3) and build post-RT visit sequences."""
    required = [ID_COL, RT_END_COL, IDH_COL, MGMT_COL, DEATH_COL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"missing columns {missing}")
    pairs = visit_columns(df.columns)
    rt = _pdate(df[RT_END_COL])
    dates = {k: _pdate(df[dc]) for k, _, dc in pairs}
    after = pd.concat([dates[k] > rt for k, _, _ in pairs], axis=1).any(axis=1)
    idhneg = df[IDH_COL].fillna("").astype(str).str.lower() == "negative"
    pop = rt.notna() & idhneg & after
    death = _pdate(df[DEATH_COL])
    death_raw = df[DEATH_COL].fillna("").astype(str).str.strip()
    dq = {"rows": int(len(df)), "n_population": int(pop.sum()),
          "visits_label_without_parseable_date": 0, "visits_on_or_before_RT_end": 0,
          "patients_visit_columns_out_of_date_order": 0, "death_value_unparseable": 0,
          "post_RT_visits": 0, "post_RT_unknown_label_visits": 0, "unknown_label_values": {}}
    patients: list[Patient] = []
    for idx in df.index[pop]:
        visits = []
        for k, rc, _ in pairs:
            raw = df.at[idx, rc]
            raw = "" if (raw is None or (isinstance(raw, float) and math.isnan(raw))) else str(raw)
            d = dates[k].at[idx]
            if pd.isna(d):
                if normalize_label(raw):
                    dq["visits_label_without_parseable_date"] += 1
                continue
            day = int((d - rt.at[idx]).days)
            if day <= 0:
                dq["visits_on_or_before_RT_end"] += 1
                continue
            visits.append(Visit(k=k, day=day, raw_label=raw))
        by_k = [v.day for v in visits]
        if by_k != sorted(by_k):
            dq["patients_visit_columns_out_of_date_order"] += 1
        visits.sort(key=lambda v: (v.day, v.k))
        dq["post_RT_visits"] += len(visits)
        for v in visits:
            norm = normalize_label(v.raw_label)
            if norm not in VOCABULARY:
                dq["post_RT_unknown_label_visits"] += 1
                dq["unknown_label_values"][norm] = dq["unknown_label_values"].get(norm, 0) + 1
        if pd.isna(death.at[idx]):
            death_day = None
            if death_raw.at[idx]:
                dq["death_value_unparseable"] += 1
        else:
            death_day = int((death.at[idx] - rt.at[idx]).days)
        mg = df.at[idx, MGMT_COL]
        mg = "" if (mg is None or (isinstance(mg, float) and math.isnan(mg))) else str(mg).strip().lower()
        patients.append(Patient(pid=str(df.at[idx, ID_COL]), visits=tuple(visits), death_day=death_day, mgmt=mg))
    gaps = [b.day - a.day for p in patients for a, b in zip(p.visits, p.visits[1:])]
    dq["n_gaps"] = len(gaps)
    dq["population_median_gap_days"] = float(np.median(gaps)) if gaps else None
    return patients, dq


# ---------------------------------------------------------------- bootstrap
def per_patient_transition_counts(cat_lists: Sequence[Sequence[str]], states: Sequence[str],
                                  labelled_only: bool) -> np.ndarray:
    index = {s: i for i, s in enumerate(states)}
    counts = np.zeros((len(cat_lists), len(states), len(states)), dtype=np.int64)
    for p, cats in enumerate(cat_lists):
        for a, b in transition_pairs(cats, labelled_only):
            counts[p, index[a], index[b]] += 1
    return counts


def bootstrap_row_proportions(counts: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED) -> np.ndarray:
    """Patient-level bootstrap: resample patients, pool counts, return (n_boot, S, S) row shares (NaN = empty row)."""
    if counts.ndim != 3 or counts.shape[1] != counts.shape[2]:
        raise ValueError("counts must be (patients, S, S)")
    if counts.shape[0] == 0:
        raise ValueError("no patients to bootstrap")
    rng = np.random.default_rng(seed)
    n = counts.shape[0]
    out = np.empty((n_boot, counts.shape[1], counts.shape[2]), dtype=float)
    for b in range(n_boot):
        pooled = counts[rng.integers(0, n, size=n)].sum(axis=0)
        rows = pooled.sum(axis=1, keepdims=True)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[b] = np.where(rows > 0, pooled / np.where(rows > 0, rows, 1), np.nan)
    return out


def transition_table(cat_lists: Sequence[Sequence[str]], labelled_only: bool,
                     n_boot: int = N_BOOT, seed: int = SEED) -> dict[str, Any]:
    states = LABELLED_STATES if labelled_only else CATEGORIES
    counts = per_patient_transition_counts(cat_lists, states, labelled_only)
    pooled = counts.sum(axis=0)
    boot = bootstrap_row_proportions(counts, n_boot, seed) if len(cat_lists) else None
    rows = {}
    for i, a in enumerate(states):
        row_total = int(pooled[i].sum())
        cells = {}
        for j, b in enumerate(states):
            cell: dict[str, Any] = {"count": int(pooled[i, j]),
                                    "row_share": (pooled[i, j] / row_total) if row_total else None,
                                    "ci95_patient_bootstrap": None, "bootstrap_undefined_replicates": None}
            if boot is not None and row_total:
                vals = boot[:, i, j]
                finite = vals[np.isfinite(vals)]
                cell["bootstrap_undefined_replicates"] = int(vals.size - finite.size)
                if finite.size:
                    cell["ci95_patient_bootstrap"] = [float(np.percentile(finite, 2.5)), float(np.percentile(finite, 97.5))]
            cells[b] = cell
        rows[a] = {"row_total": row_total, "to": cells}
    return {"states": list(states), "labelled_only": labelled_only,
            "n_patients": len(cat_lists),
            "n_patients_contributing_pairs": int((counts.sum(axis=(1, 2)) > 0).sum()),
            "bootstrap": {"B": n_boot, "seed": seed, "unit": "patient", "interval": "percentile 2.5/97.5"},
            "rows": rows}


# ---------------------------------------------------------------- per-rule analysis
def analyse_rule(patients: Sequence[Patient], lookup: dict[str, dict[str, str]], rule: Rule) -> dict[str, Any]:
    outs = []
    for p in patients:
        cats = [classify(v.raw_label, lookup, rule) for v in p.visits]
        outs.append((p, sequence_outcome(cats, [v.day for v in p.visits], p.death_day, rule.u_mode)))
    first_p = [(p, o) for p, o in outs if o["has_first_p"]]
    den = [(p, o) for p, o in first_p if o["b1_in_denominator"]]
    b1 = proportion(sum(o["b1_event"] for _, o in den), len(den))
    next_dist = {c: proportion(sum(o["next_category"] == c for _, o in den), len(den))
                 for c in (CATEGORIES if rule.u_mode == "U_nonevent" else LABELLED_STATES)}
    days_next = [o["days_to_next"] for _, o in den]
    b1.update({
        "next_label_distribution": next_dist,
        "median_days_to_next": float(np.median(days_next)) if days_next else None,
        "n_first_p_calls": len(first_p),
        "n_first_p_without_later_visit_in_rule_excluded": len(first_p) - len(den),
    })
    sus = [(p, o) for p, o in den if o["sustained_in_denominator"]]
    sustained = proportion(sum(o["sustained_event"] for _, o in sus), len(sus))
    sustained["definition"] = "next two visits in rule both X; denominator = first P calls with >= 2 later visits in rule"
    sustained["over_B1_denominator"] = proportion(sum(o["sustained_event"] for _, o in den), len(den))

    early = [o for _, o in den if o["first_p_day"] <= WINDOW_DAYS]
    late = [o for _, o in den if o["first_p_day"] > WINDOW_DAYS]
    timing: dict[str, Any] = {
        f"first_P_le_{WINDOW_DAYS}d": proportion(sum(o["b1_event"] for o in early), len(early)),
        f"first_P_gt_{WINDOW_DAYS}d": proportion(sum(o["b1_event"] for o in late), len(late)),
    }
    if len(early) >= TIMING_MIN_STRATUM and len(late) >= TIMING_MIN_STRATUM:
        d, lo, hi = newcombe_hybrid_diff(sum(o["b1_event"] for o in early), len(early),
                                         sum(o["b1_event"] for o in late), len(late))
        timing["difference_early_minus_late"] = {"estimate": d, "ci95_newcombe_hybrid_score": [lo, hi]}
    else:
        timing["difference_early_minus_late"] = None
        timing["note"] = f"a stratum has < {TIMING_MIN_STRATUM} patients; counts only (plan section 5)"

    b2_den = [o for _, o in outs if o["b2_in_denominator"]]
    b2 = proportion(sum(o["b2_event"] for o in b2_den), len(b2_den))
    b2["below_section7_minimum"] = len(b2_den) < B2_MIN_DENOMINATOR

    comp_cats = list(LABELLED_STATES) + (["U"] if rule.u_mode == "U_nonevent" else []) + \
        ["no_later_visit", "death_before_later_visit"]
    composite = {c: proportion(sum(o["composite"] == c for _, o in first_p), len(first_p)) for c in comp_cats}

    return {
        "rule_id": rule.rule_id, "is_primary": rule == PRIMARY_RULE,
        "B1": b1, "B1_sustained": sustained, "B1_by_timing": timing, "B2": b2,
        "composite_of_first_P_calls": composite,
        "data_flags": {
            "death_before_first_P": sum(o["death_before_first_p"] for _, o in first_p),
            "later_visit_after_recorded_death": sum(o["later_visit_after_death"] for _, o in first_p),
        },
        "_outcomes": outs,
    }


def visit_process_check(outcomes: Sequence[tuple[Patient, dict[str, Any]]], population_median_gap: Optional[float]) -> dict[str, Any]:
    gaps = [o["gap_to_next_any_visit"] for _, o in outcomes if o["has_first_p"] and o["gap_to_next_any_visit"] is not None]
    med = float(np.median(gaps)) if gaps else None
    ratio = (med / population_median_gap) if (med is not None and population_median_gap) else None
    flagged = ratio is not None and (ratio > VISIT_RATIO_FLAG or ratio < 1 / VISIT_RATIO_FLAG)
    return {
        "median_gap_first_P_to_next_visit_days": med, "n": len(gaps),
        "population_median_gap_days": population_median_gap, "ratio": ratio, "flagged": flagged,
        "sentence": ("scan timing after a progression label differs from routine timing; "
                     "B1 reflects the next scan actually done") if flagged else None,
    }


def mgmt_table(outcomes: Sequence[tuple[Patient, dict[str, Any]]]) -> dict[str, Any]:
    def group(m: str) -> str:
        return m if m in ("negative", "positive") else "missing_or_unusable"
    res: dict[str, Any] = {}
    for name, den_key, ev_key in (("B1", "b1_in_denominator", "b1_event"), ("B2", "b2_in_denominator", "b2_event")):
        den = [(p, o) for p, o in outcomes if o[den_key]]
        tab = {}
        for g in ("negative", "positive", "missing_or_unusable"):
            sub = [o for p, o in den if group(p.mgmt) == g]
            tab[g] = {"n": len(sub), "events": int(sum(o[ev_key] for o in sub))}
        tab["missing_share"] = (tab["missing_or_unusable"]["n"] / len(den)) if den else None
        res[name] = tab
    res["note"] = "complete-case descriptive only; no inference (plan section 0 item 10)"
    return res


def exploratory_cif(outcomes: Sequence[tuple[Patient, dict[str, Any]]], b1_denominator: int) -> dict[str, Any]:
    triggered = b1_denominator >= CIF_TRIGGER_N
    res: dict[str, Any] = {"triggered": triggered, "trigger": f"primary B1 denominator >= {CIF_TRIGGER_N}",
                           "b1_denominator": b1_denominator, "label": "EXPLORATORY"}
    if triggered:
        sub = [o for _, o in outcomes if o["has_first_p"]]
        res["cif_X_at_84d_aalen_johansen"] = aalen_johansen_cif(
            [o["cif_time"] for o in sub], [o["cif_type"] for o in sub], WINDOW_DAYS)
        res["n"] = len(sub)
        res["definition"] = ("time from first P visit; event = next labelled visit X; competing = next labelled "
                             "visit P/Ps/D or death; censored at last post-RT visit if neither")
    return res


# ---------------------------------------------------------------- sentences
def _pct(v: float) -> str:
    return f"{100 * v:.1f}%"


def use_threshold_sentence(b1: dict[str, Any]) -> dict[str, Any]:
    if b1["estimate"] is None:
        return {"case": "no_denominator", "sentence": "B1 has no denominator; no use-threshold statement."}
    est, (_, hi) = b1["estimate"], b1["ci95_clopper_pearson"]
    if hi < USE_UPPER_RARE:
        return {"case": "rare", "sentence": "label contradiction is too rare to bias reported metrics by more than about 5 points"}
    if est >= USE_POINT_MATERIAL:
        return {"case": "material", "sentence": ("material for benchmark users: reported metrics on this label set may be "
                                                 f"biased by up to {_pct(est)} on the progression class")}
    return {"case": "indistinguishable", "sentence": "not distinguishable from either"}


def b2_comparison_row(lo: float, hi: float) -> tuple[str, str, str]:
    """Plan loop 5 section 9: exhaustive, mutually exclusive rows (a)-(f), checked in order."""
    if not (0.0 <= lo <= hi <= 1.0):
        raise ValueError(f"invalid CI [{lo}, {hi}]")
    if lo > DEFINITION_DOUBT:
        return ("a_above_0.40", "Above published values.",
                "B2 reported but not used as a transport row (definition doubt)")
    if hi < RADBRUCH_2015:
        return ("b_below_0.114", "Below published values.", "B2 joins; flagged as possibly definitional")
    if lo <= RADBRUCH_2015 and hi < RANO2_UPPER:
        return ("c_contains_0.114_below_0.30", "Consistent with Radbruch 2015; below RANO 2.0's upper range.",
                "B2 joins the transport rows; tau re-estimated")
    if lo <= RADBRUCH_2015:
        return ("d_contains_0.114_reaches_0.30", "Does not distinguish between published values.",
                "B2 joins with its CI; no scenario change")
    if hi < RANO2_UPPER:
        return ("e_between_0.114_and_0.30", "Above Radbruch 2015 but below RANO 2.0's upper range.",
                "B2 joins the transport rows; tau re-estimated")
    return ("f_above_0.114_reaches_0.30", "Above Radbruch 2015; within RANO 2.0's range.",
            "B2 joins; the integration's high-p_FP scenario is retained as plausible")


def b2_comparison(b2: dict[str, Any]) -> dict[str, Any]:
    if b2["estimate"] is None:
        return {"case": "no_denominator", "sentence": None, "integration_decision": None, "reportable": False}
    lo, hi = b2["ci95_clopper_pearson"]
    res = b2_comparison_row(lo, hi)
    out = {"case": res[0], "sentence": res[1], "integration_decision": res[2], "ci95": [lo, hi],
           "reportable": not b2["below_section7_minimum"]}
    if b2["below_section7_minimum"]:
        out["reported_instead"] = f"B2 very imprecise, counts only (denominator {b2['n']} < {B2_MIN_DENOMINATOR}; plan section 7)"
    return out


def headline_sentence(b1: dict[str, Any], b2: dict[str, Any], provenance: str) -> Optional[str]:
    if provenance not in PROVENANCE_CHOICES:
        raise ValueError(f"provenance {provenance!r}")
    if b1["estimate"] is None or b2["estimate"] is None:
        return None
    b1lo, b1hi = b1["ci95_clopper_pearson"]
    b2lo, b2hi = b2["ci95_clopper_pearson"]
    s = (f"In this public benchmark, {_pct(b1['estimate'])} (95% CI {_pct(b1lo)}-{_pct(b1hi)}) of first progression "
         f"labels were followed by a non-progression label at the next labelled visit; {_pct(b2['estimate'])} "
         f"(95% CI {_pct(b2lo)}-{_pct(b2hi)}) of first suspicious visits were labelled pseudoprogression.")
    if provenance == "later_or_no_reply":
        s += " Label timing is undocumented; these are label-consistency figures, not clinical rates."
    return s


def headline_range(per_rule: Sequence[dict[str, Any]], key: str,
                   rules: Sequence[Rule] = ONE_SWITCH_RULES,
                   wording: str = "across all pre-specified label rules") -> dict[str, Any]:
    """[min, max] of point estimates over `rules` (default: primary + 3 single switches)."""
    ids = {r.rule_id for r in rules}
    missing = ids - {r["rule_id"] for r in per_rule}
    if missing:
        raise ValueError(f"rules not analysed: {sorted(missing)}")
    vals = [(r["rule_id"], r[key]["estimate"]) for r in per_rule
            if r["rule_id"] in ids and r[key]["estimate"] is not None]
    if not vals:
        return {"min": None, "max": None, "n_rules": 0, "line": None}
    lo = min(vals, key=lambda t: t[1])
    hi = max(vals, key=lambda t: t[1])
    return {"min": lo[1], "min_rule": lo[0], "max": hi[1], "max_rule": hi[0], "n_rules": len(vals),
            "rules": sorted(ids), "line": f"{wording}, {_pct(lo[1])}-{_pct(hi[1])}"}


# ---------------------------------------------------------------- assembly
def run_audit(df: pd.DataFrame, lookup: dict[str, dict[str, str]], provenance: str,
              n_boot: int = N_BOOT, seed: int = SEED) -> dict[str, Any]:
    patients, dq = parse_frame(df)
    per_rule = [analyse_rule(patients, lookup, r) for r in ALL_RULES]
    primary = next(r for r in per_rule if r["is_primary"])
    prim_outs = primary["_outcomes"]
    cat_lists = [[classify(v.raw_label, lookup, PRIMARY_RULE) for v in p.visits] for p, _ in prim_outs]
    result = {
        "estimand_frame": "label-quality audit of a public benchmark; not a clinical estimate (plan header)",
        "confirmatory": False,
        "primary_rule": PRIMARY_RULE.rule_id,
        "data_quality": dq,
        "B1": primary["B1"],
        "B1_sustained": primary["B1_sustained"],
        "B1_by_timing": primary["B1_by_timing"],
        "B2": primary["B2"],
        "composite_of_first_P_calls": primary["composite_of_first_P_calls"],
        "visit_process_check": visit_process_check(prim_outs, dq["population_median_gap_days"]),
        "transition_tables_primary_rule": {
            "labelled_visits_U_skipped": transition_table(cat_lists, True, n_boot, seed),
            "all_visits_U_as_state": transition_table(cat_lists, False, n_boot, seed),
        },
        "sensitivity_table": [
            {"rule_id": r["rule_id"], "is_primary": r["is_primary"],
             "in_headline_range": r["rule_id"] in {x.rule_id for x in ONE_SWITCH_RULES},
             "B1": {k: r["B1"][k] for k in ("x", "n", "estimate", "ci95_clopper_pearson")},
             "B1_sustained": {k: r["B1_sustained"][k] for k in ("x", "n", "estimate", "ci95_clopper_pearson")},
             "B2": {k: r["B2"][k] for k in ("x", "n", "estimate", "ci95_clopper_pearson")},
             "data_flags": r["data_flags"]}
            for r in per_rule],
        "headline_range": {"B1": headline_range(per_rule, "B1"), "B2": headline_range(per_rule, "B2")},
        "secondary_range_full_factorial": {
            k: headline_range(per_rule, k, ALL_RULES, "across the full 8-rule factorial of label rules")
            for k in ("B1", "B2")},
        "use_threshold_section2": use_threshold_sentence(primary["B1"]),
        "b2_comparison_section9": b2_comparison(primary["B2"]),
        "headline_section8": {"provenance_at_freeze": provenance,
                              "sentence": headline_sentence(primary["B1"], primary["B2"], provenance)},
        "mgmt_complete_case": mgmt_table(prim_outs),
        "exploratory_cif": exploratory_cif(prim_outs, primary["B1"]["n"]),
        "b2_exposure_status": ("possibly exposed unless paper/trackB_exposure_note_2026-12-13.md states that no "
                               "pseudoprogression tally was seen (plan section 13)"),
        "checks_against_D": {
            "n_population": dq["n_population"], "D_n_primary": D_N_PRIMARY,
            "n_population_matches_D": dq["n_population"] == D_N_PRIMARY,
            "population_median_gap_days": dq["population_median_gap_days"],
            "D_population_median_gap_days": D_POPULATION_MEDIAN_GAP,
            "median_gap_matches_D": dq["population_median_gap_days"] == D_POPULATION_MEDIAN_GAP,
        },
    }
    return result


def run_denominators(df: pd.DataFrame, lookup: dict[str, dict[str, str]]) -> dict[str, Any]:
    """Plan section 15 step 7 / section 7: denominators as counts only, no numerator is returned."""
    patients, dq = parse_frame(df)
    rows = []
    for rule in ALL_RULES:
        r = analyse_rule(patients, lookup, rule)
        rows.append({"rule_id": rule.rule_id, "is_primary": rule == PRIMARY_RULE,
                     "n_first_P_calls": r["B1"]["n_first_p_calls"], "B1_denominator": r["B1"]["n"],
                     "B1_sustained_denominator": r["B1_sustained"]["n"], "B2_denominator": r["B2"]["n"]})
    prim = next(x for x in rows if x["is_primary"])
    return {"counts_only": True, "primary_rule": PRIMARY_RULE.rule_id,
            "n_population": dq["n_population"], "denominators": rows,
            "B2_below_section7_minimum": prim["B2_denominator"] < B2_MIN_DENOMINATOR,
            "exploratory_cif_will_trigger": prim["B1_denominator"] >= CIF_TRIGGER_N,
            "unknown_label_visits": dq["post_RT_unknown_label_visits"]}


def _clean(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items() if not str(k).startswith("_")}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        f = float(obj)
        return None if not math.isfinite(f) else f
    return obj


def write_json_once(path: _Path, payload: dict[str, Any]) -> None:
    """Write with exclusive create: never overwrites, even under a race."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(_clean(payload), indent=1, allow_nan=False)
    with open(path, "x", encoding="utf-8") as fh:
        fh.write(text)


# ---------------------------------------------------------------- gates
def check_no_overwrite(out_path: _Path) -> None:
    if out_path.exists():
        raise GateError(f"refusing to overwrite existing output {out_path}")


def check_real_mode_gates(lock_path: _Path, exposure_path: _Path,
                          lookup_path: _Path = LOOKUP_PATH, script_path: _Path = SCRIPT_PATH,
                          plan_path: _Path = PLAN_PATH) -> dict[str, str]:
    """Plan section 15 gates. Returns the registration URL and verified hashes, or raises GateError."""
    if not lock_path.is_file():
        raise GateError(f"lock file missing: {lock_path} (plan section 15 step 4 hard gate)")
    lock_text = lock_path.read_text(encoding="utf-8")
    m = REGISTRATION_RE.search(lock_text)
    if not m:
        raise GateError(f"lock file {lock_path} has no 'REGISTRATION_URL: http...' line")
    if not exposure_path.is_file() or not exposure_path.read_text(encoding="utf-8").strip():
        raise GateError(f"exposure note missing or empty: {exposure_path} (plan section 15 step 1)")
    lookup_hash, script_hash = sha256_lf(lookup_path), sha256_lf(script_path)
    lm, sm = LOOKUP_HASH_RE.search(lock_text), SCRIPT_HASH_RE.search(lock_text)
    if not lm or lm.group(1).lower() != lookup_hash:
        raise GateError(f"LOOKUP_SHA256 in lock file missing or != {lookup_hash}")
    if not sm or sm.group(1).lower() != script_hash:
        raise GateError(f"AUDIT_SCRIPT_SHA256 in lock file missing or != {script_hash}")
    if not plan_path.is_file():
        raise GateError(f"plan file missing: {plan_path}")
    plan_hash = sha256_lf(plan_path)
    pm = PLAN_HASH_RE.search(lock_text)
    if not pm or pm.group(1).lower() != plan_hash:
        raise GateError(f"PLAN_SHA256 in lock file missing or != {plan_hash} ({plan_path.name})")
    return {"registration_url": m.group(1), "lookup_sha256_lf": lookup_hash, "audit_script_sha256_lf": script_hash,
            "plan_file": plan_path.name, "plan_sha256_lf": plan_hash}


# ---------------------------------------------------------------- synthetic data
def generate_synthetic_frame(n_patients: int, seed: int) -> pd.DataFrame:
    """Fake patients in the real column layout. Labels follow a made-up Markov chain."""
    if n_patients < 1:
        raise ValueError("n_patients must be >= 1")
    rng = np.random.default_rng(seed)
    labelled = ["response", "stable", "progression", "pseudo progression", "distant progression",
                "response, pseudo progression", "response, distant progression", "stable, distant progression"]
    start = np.array([0.10, 0.40, 0.25, 0.08, 0.03, 0.03, 0.02, 0.02])
    after_prog = np.array([0.08, 0.17, 0.55, 0.06, 0.06, 0.02, 0.03, 0.03])
    after_other = np.array([0.15, 0.45, 0.22, 0.06, 0.04, 0.03, 0.03, 0.02])
    fmt = lambda d: d.strftime(DATE_FORMAT)
    rows = []
    for i in range(n_patients):
        row = {c: "" for c in REAL_HEADER}
        row[ID_COL] = f"SYN{i:04d}"
        row["Sex"] = str(rng.choice(["M", "F"]))
        row[IDH_COL] = "negative" if rng.random() < 0.85 else "positive"
        row[MGMT_COL] = str(rng.choice(["negative", "positive", "?", ""], p=[0.42, 0.22, 0.01, 0.35]))
        rt_end = pd.Timestamp("2015-01-01") + pd.Timedelta(days=int(rng.integers(0, 1500)))
        if rng.random() > 0.05:
            row[RT_END_COL] = fmt(rt_end)
        n_vis = int(rng.integers(1, 11))
        day = int(rng.integers(5, 45)) if rng.random() > 0.03 else -int(rng.integers(1, 30))
        prev = None
        for k in range(1, n_vis + 1):
            suffix = REAL_HEADER[4 + k][len("Response_"):]
            probs = after_prog if prev == "progression" else after_other if prev is not None else start
            lab = "" if rng.random() < 0.05 else str(rng.choice(labelled, p=probs / probs.sum()))
            row["Anonym" + suffix] = fmt(rt_end + pd.Timedelta(days=day))
            row["Response_" + suffix] = lab
            prev = lab or prev
            day += int(rng.integers(30, 130))
        if rng.random() < 0.45:
            row[DEATH_COL] = fmt(rt_end + pd.Timedelta(days=day - int(rng.integers(0, 60))))
        row["AgeAtStudyDate"] = str(int(rng.integers(30, 80)))
        rows.append(row)
    return pd.DataFrame(rows, columns=list(REAL_HEADER)).astype(str)


# ---------------------------------------------------------------- CLI
def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--synthetic", action="store_true", help="run on generated fake patients")
    ap.add_argument("--denominators-only", action="store_true",
                    help="plan section 15 step 7: write B1/B2 denominators as counts only; required before the real full run")
    ap.add_argument("--n-patients", type=int, default=180, help="synthetic only")
    ap.add_argument("--synthetic-seed", type=int, default=7, help="synthetic only")
    ap.add_argument("--out", type=_Path, default=None, help="synthetic only; real-mode output path is fixed")
    ap.add_argument("--provenance", choices=PROVENANCE_CHOICES, default="later_or_no_reply",
                    help="provenance at the freeze tag (plan section 8); default = no reply")
    return ap


def main(argv: Optional[Sequence[str]] = None, root: Optional[_Path] = None) -> int:
    args = _parser().parse_args(argv)
    root = (root or PROJECT_ROOT).resolve()
    lookup = load_lookup(LOOKUP_PATH)
    stamp = _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")
    try:
        if args.synthetic:
            tag = "DENOMINATORS_" if args.denominators_only else ""
            out = args.out if args.out is not None else (
                root / "output" / f"trackB_audit_SYNTHETIC_{tag}seed{args.synthetic_seed}_n{args.n_patients}.json")
            check_no_overwrite(out)
            df = generate_synthetic_frame(args.n_patients, args.synthetic_seed)
            meta = {"mode": "SYNTHETIC", "warning": "FAKE PATIENTS. Not data. Not a result.",
                    "synthetic_seed": args.synthetic_seed, "n_patients_generated": args.n_patients}
        else:
            if args.out is not None:
                raise GateError("--out is not allowed in real mode; the real output path is fixed")
            denom_path = root / "output" / DENOM_OUTPUT_NAME
            out = denom_path if args.denominators_only else root / "output" / REAL_OUTPUT_NAME
            gates = check_real_mode_gates(root / "paper" / LOCK_NAME, root / "paper" / EXPOSURE_NAME)
            check_no_overwrite(out)
            if not args.denominators_only and not denom_path.is_file():
                raise GateError(f"run --denominators-only first and log the counts (plan section 15 step 7): {denom_path} missing")
            csv_path = root / "data" / "external" / "burdenko_clinical.csv"
            df = pd.read_csv(csv_path, dtype=str, keep_default_na=False)
            meta = {"mode": "REAL", **gates, "csv_sha256_raw": sha256_raw(csv_path)}
            if not args.denominators_only:
                meta["denominators_file_sha256_raw"] = sha256_raw(denom_path)
    except GateError as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2
    result = run_denominators(df, lookup) if args.denominators_only else run_audit(df, lookup, args.provenance)
    payload = {**meta, "run_utc": stamp, "plan": "paper/trackB_plan_loop5_2026-12-14.md",
               "lookup_sha256_lf": sha256_lf(LOOKUP_PATH), "audit_script_sha256_lf": sha256_lf(SCRIPT_PATH),
               "seed": SEED, "n_boot": N_BOOT, **result}
    try:
        write_json_once(out, payload)
    except FileExistsError:
        print(f"REFUSED: output appeared during the run: {out}", file=sys.stderr)
        return 2
    print(f"[{meta['mode']}] wrote {out}")
    if args.denominators_only:
        prim = next(x for x in result["denominators"] if x["is_primary"])
        print(f"denominators (counts only): B1 n={prim['B1_denominator']}  B2 n={prim['B2_denominator']}  "
              f"B2 below section-7 minimum: {result['B2_below_section7_minimum']}")
    else:
        b1, b2 = result["B1"], result["B2"]
        print(f"B1 {b1['x']}/{b1['n']}  B2 {b2['x']}/{b2['n']}  use-threshold: "
              f"{result['use_threshold_section2']['case']}  B2 case: {result['b2_comparison_section9']['case']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
