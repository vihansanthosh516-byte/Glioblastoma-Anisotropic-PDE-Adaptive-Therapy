"""Track B pre-lock, DATES AND COVARIATES ONLY (loop 3, 2026-12-13).

Reads no Response_* column and no AnonymDeath column (outcome-blind).
Re-derives the n=100 primary population with the exact rule used in
src/integration_feasibility_v2.py line 140-143, and writes follow-up support counts.
"""
import json
from pathlib import Path as _Path

import pandas as pd

ROOT = _Path(__file__).resolve().parent.parent
BUR = ROOT / "data" / "external" / "burdenko_clinical.csv"
OUT = ROOT / "output" / "trackB_dates_only_prelock_2026-12-13.json"

hdr = pd.read_csv(BUR, nrows=0).columns.tolist()
fups = [c for c in hdr if c.startswith("Anonym") and c.endswith("_fup")]
cols = ["AnonymPatientID", "AnonymEnd of RT", "IDH1/2", "MGMT"] + fups
assert not any(c.startswith("Response") or c == "AnonymDeath" for c in cols)
b = pd.read_csv(BUR, dtype=str, usecols=cols)
pdate = lambda s: pd.to_datetime(s, format="%m/%d/%y", errors="coerce")
rt = pdate(b["AnonymEnd of RT"])
D = pd.concat([pdate(b[c]) for c in fups], axis=1)
after = pd.concat([D[c] > rt for c in D.columns], axis=1).any(axis=1)
idhneg = b["IDH1/2"].fillna("").str.lower() == "negative"
pop = rt.notna() & idhneg & after

days = D.sub(rt, axis=0).apply(lambda s: s.dt.days)
days_post = days.where(days > 0)
first_post = days_post.min(axis=1)
last_post = days_post.max(axis=1)
n_post = days_post.notna().sum(axis=1)
span = last_post - first_post
gaps = []
for i in pop[pop].index:
    v = sorted(days_post.loc[i].dropna().tolist())
    gaps += [v[j + 1] - v[j] for j in range(len(v) - 1)]
g = pd.Series(gaps, dtype=float)
P = pop
mg = b.loc[P, "MGMT"].fillna("").str.strip().str.lower()

out = {
    "rule_quoted_from": "src/integration_feasibility_v2.py L139-143: rt.notna() & (IDH1/2.lower()=='negative') & any(fup_date > RT_end)",
    "n_primary_rederived": int(P.sum()),
    "mgmt_values_in_primary": mg.replace("", "<blank>").value_counts().to_dict(),
    "postRT_visits_per_patient": {"median": float(n_post[P].median()), "min": int(n_post[P].min()), "max": int(n_post[P].max()),
                                  "n_with_only_1_postRT_visit": int((n_post[P] == 1).sum())},
    "n_with_visit_>=84d_after_first_postRT_visit": int((span[P] >= 84).sum()),
    "n_first_postRT_visit_within_84d_of_RT_end": int((first_post[P] <= 84).sum()),
    "n_any_postRT_visit_>84d_after_RT_end": int((last_post[P] > 84).sum()),
    "first_postRT_visit_day_quartiles": [float(x) for x in first_post[P].quantile([.25, .5, .75])],
    "visit_gap_days_quartiles": [float(x) for x in g.quantile([.25, .5, .75])],
    "n_gaps": int(len(g)),
    "data_cut_max_fup_date": str(D.max().max().date()),
    "note": "No Response_* or AnonymDeath column was read. Counts are visit-date counts, not first-call counts.",
}
OUT.write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
