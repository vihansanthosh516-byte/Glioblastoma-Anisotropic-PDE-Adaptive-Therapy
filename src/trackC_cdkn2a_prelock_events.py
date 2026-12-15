"""Track C loop 4, pre-lock item 5: LIMITED OUTCOME ACCESS (plan section 5, deviation-class step).

Counts, for the main cohort only and with NO exposure split:
  n event-free and still under follow-up at the 91-day landmark, and total events after it, for OS and PFI.
These two numbers per endpoint feed the C1 precision gate. Nothing else about outcomes is computed or
written. The script refuses to run unless --confirm-limited-outcome-access is given, refuses to overwrite,
and appends a timestamped line to output/trackC_deviation_log.md.

This was NOT run by the build agent: the build brief forbids any outcome read before lock. Running it is
the user's decision (it is an outcome look, though without exposure).
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import trackC_cdkn2a_cohort as K
import trackC_cdkn2a_common as C

DEVIATION_LOG = C.OUTPUT / "trackC_deviation_log.md"


def count_events(cohort_pids: pd.Series, outcomes: pd.DataFrame) -> dict:
    """outcomes: pid + OS/PFI event and time columns. Only totals, never split by any exposure."""
    o = outcomes[outcomes["pid"].isin(set(cohort_pids))]
    res = {}
    for ep, (ev_col, t_col) in C.POSTLOCK_OUTCOME_COLUMNS.items():
        t = pd.to_numeric(o[t_col], errors="coerce")
        e = pd.to_numeric(o[ev_col], errors="coerce")
        ok = t.notna() & e.notna()
        at_risk = ok & (t > C.LANDMARK_DAYS)
        res[ep] = {"n_with_outcome": int(ok.sum()), "n_event_free_at_landmark": int(at_risk.sum()),
                   "events_after_landmark": int((at_risk & (e == 1)).sum())}
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--confirm-limited-outcome-access", action="store_true")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    if not a.confirm_limited_outcome_access:
        raise SystemExit("refusing: item 5 reads outcome columns. Re-run with --confirm-limited-outcome-access "
                         "only if the user has decided to take this pre-lock outcome look.")
    date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    out = a.out or C.OUTPUT / f"trackC_prelock_events_{date}.json"
    if out.exists():
        raise C.OverwriteRefusedError(f"refusing to overwrite {out}")
    df = K.build_frame()
    cohort = df.loc[K.main_cohort_mask(df), "pid"]
    cols = ["bcr_patient_barcode"] + [c for pair in C.POSTLOCK_OUTCOME_COLUMNS.values() for c in pair]
    raw = pd.read_csv(C.CLINICAL_CSV, dtype=str, usecols=cols)
    raw["pid"] = raw["bcr_patient_barcode"].str[:12]
    raw = raw.groupby("pid", sort=True).first().reset_index()
    ts = datetime.now(timezone.utc).isoformat()
    res = {"plan": "paper/trackC_plan_loop4_2026-12-13.md", "step": "pre-lock item 5, limited outcome access",
           "deviation_class": True, "accessed_utc": ts, "exposure_split": False,
           "landmark_days": C.LANDMARK_DAYS, "n_cohort": int(len(cohort)),
           "columns_read": cols, "endpoints": count_events(cohort, raw)}
    C.write_json_new(out, res)
    with open(DEVIATION_LOG, "a", encoding="utf-8") as f:
        f.write(f"- {ts}: pre-lock item 5 run (limited outcome access, totals only, no exposure split) -> {out.name}\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
