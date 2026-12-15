"""Track B new-method DATA CHECK (read-only, 2026-12-15).

Reads: header, dates, IDH, MGMT, age, sex, AnonymDeath (format / count / date arithmetic only).
Does NOT read any Response_* column and never cross-tabulates death with labels.
Population (dates + IDH only): RT end present, IDH == negative, >=2 follow-up dates strictly after RT end.
"""
import json
from pathlib import Path as _Path

import numpy as np
import pandas as pd

ROOT = _Path(__file__).resolve().parent.parent
BUR = ROOT / "data" / "external" / "burdenko_clinical.csv"
OUT = ROOT / "output" / "trackB_newmethod_datacheck_2026-12-15.json"

hdr = pd.read_csv(BUR, nrows=0).columns.tolist()
fups = [c for c in hdr if c.startswith("Anonym") and c.endswith("_fup")]
cols = ["AnonymPatientID", "Sex", "IDH1/2", "MGMT", "AgeAtStudyDate", "AnonymDate of surgery",
        "AnonymStart of RT", "AnonymEnd of RT", "AnonymDeath"] + fups
assert not any(c.startswith("Response") for c in cols)
b = pd.read_csv(BUR, dtype=str, usecols=cols)
pdate = lambda s: pd.to_datetime(s.str.strip().replace("", np.nan), format="%m/%d/%y", errors="coerce")

rt = pdate(b["AnonymEnd of RT"])
surg = pdate(b["AnonymDate of surgery"])
F = pd.concat([pdate(b[c]) for c in fups], axis=1)
raw_death = b["AnonymDeath"].fillna("").str.strip()
death = pdate(b["AnonymDeath"])
n = len(b)

res = {"n_patients": n, "source": str(BUR.relative_to(ROOT)).replace("\\", "/")}
res["fup_date_columns"] = fups
res["age_median_iqr"] = [float(x) for x in pd.to_numeric(b["AgeAtStudyDate"], errors="coerce").quantile([.5, .25, .75])]
res["sex_counts"] = b["Sex"].fillna("NA").value_counts().to_dict()
res["idh_counts"] = b["IDH1/2"].fillna("blank").str.lower().value_counts().to_dict()
res["mgmt_counts"] = b["MGMT"].fillna("blank").str.lower().value_counts().to_dict()

# Death column format
nonempty = raw_death != ""
res["death_nonempty"] = int(nonempty.sum())
res["death_nonempty_parse_ok"] = int(death.notna().sum())
res["death_unparseable_values"] = raw_death[nonempty & death.isna()].tolist()
res["date_format_example"] = {"death": raw_death[nonempty].iloc[0], "fup1": str(b[fups[0]].iloc[0])}
res["rt_end_missing"] = int(rt.isna().sum())

last_fup = F.max(axis=1)
last_contact = pd.concat([last_fup, death], axis=1).max(axis=1)
res["no_followup_dates_at_all"] = int(last_fup.isna().sum())
d_after = death > last_fup
res["death_after_last_fup"] = int(d_after.sum())
res["death_on_or_before_last_fup"] = int((death <= last_fup).sum())
res["death_with_no_fup_dates"] = int((death.notna() & last_fup.isna()).sum())
res["death_before_rt_end"] = int((death < rt).sum())
gap = (death - last_fup).dt.days[d_after]
res["gap_last_fup_to_death_days_median_iqr_min_max"] = [float(x) for x in
    list(gap.quantile([.5, .25, .75])) + [gap.min(), gap.max()]]
res["max_date_in_file"] = str(pd.concat([F.stack(), death.dropna()]).max().date())
res["note_dates"] = "Dates are anonymised with preserved intra-patient shift (TCIA); calendar data-cutoff is not recoverable."

# Blank death: how long were these patients observed?
blank = ~nonempty & last_fup.notna() & rt.notna()
t_blank = (last_fup - rt).dt.days[blank]
res["blank_death_patients_with_fup"] = int(blank.sum())
res["blank_death_rt_to_last_fup_days_median_iqr"] = [float(x) for x in t_blank.quantile([.5, .25, .75])]
res["blank_death_with_last_fup_gt_365d_after_rt"] = int((t_blank > 365).sum())
res["blank_death_with_last_fup_gt_730d_after_rt"] = int((t_blank > 730).sum())

# Per patient last contact
res["last_contact_rt_to_last_contact_days_median_iqr_all"] = [float(x) for x in
    (last_contact - rt).dt.days.quantile([.5, .25, .75])]
res["last_contact_surgery_to_last_contact_days_median_iqr_all"] = [float(x) for x in
    (last_contact - surg).dt.days.quantile([.5, .25, .75])]

# Analysis population: RT end present, IDH negative, >=2 visits strictly after RT end
D = F.sub(rt, axis=0).apply(lambda s: s.dt.days)
npost = (D > 0).sum(axis=1)
idhneg = b["IDH1/2"].fillna("").str.lower() == "negative"
res["idh_negative_with_rt_end"] = int((idhneg & rt.notna()).sum())
res["idhneg_rt_ge1_post_rt_visit"] = int((idhneg & rt.notna() & (npost >= 1)).sum())
pop = idhneg & rt.notna() & (npost >= 2)
res["POP_idhneg_rt_ge2_post_rt_visits"] = int(pop.sum())
res["POP_post_rt_visit_count_distribution"] = {int(k): int(v) for k, v in npost[pop].value_counts().sort_index().items()}
res["POP_ge3_post_rt_visits"] = int((idhneg & rt.notna() & (npost >= 3)).sum())

# Follow-up in POP
tl = (last_contact - rt).dt.days[pop]
tf = (last_fup - rt).dt.days[pop]
res["POP_rt_to_last_fup_days_median_iqr"] = [float(x) for x in tf.quantile([.5, .25, .75])]
res["POP_rt_to_last_contact_days_median_iqr"] = [float(x) for x in tl.quantile([.5, .25, .75])]
ev = nonempty & death.notna()
res["POP_deaths_nonblank"] = int(ev[pop].sum())
res["POP_blank_death"] = int((~ev)[pop].sum())
res["POP_death_after_last_fup"] = int(d_after[pop].sum())
res["POP_death_on_or_before_last_fup"] = int((death <= last_fup)[pop].sum())
res["POP_mgmt_counts"] = b.loc[pop, "MGMT"].fillna("blank").str.lower().value_counts().to_dict()

# Death times from RT end (OS clock) in POP
os_t = ((death - rt).dt.days)[pop & ev]
res["POP_death_days_from_RT_end_median_iqr_min_max"] = [float(x) for x in
    list(os_t.quantile([.5, .25, .75])) + [os_t.min(), os_t.max()]]

# Reverse Kaplan-Meier median follow-up (censor = blank death; time = RT end -> last contact)
def km_median(t, event):
    order = np.argsort(t)
    t, event = np.asarray(t)[order], np.asarray(event)[order]
    S, atrisk = 1.0, len(t)
    for ti, ei in zip(t, event):
        if ei:
            S *= 1 - 1 / atrisk
        atrisk -= 1
        if S <= 0.5:
            return float(ti)
    return None

res["POP_reverse_KM_median_followup_days"] = km_median(tl.values, (~ev[pop]).astype(int).values)
res["POP_KM_median_OS_days_from_RT_end"] = km_median(tl.values, ev[pop].astype(int).values)
res["POP_n_with_nonpositive_time"] = int((tl <= 0).sum())

# Immortal-time / landmark feasibility: events after landmarks (death time from RT end)
for lm in (90, 180):
    alive = pop & ((~ev) | ((death - rt).dt.days > lm))
    # require a post-RT visit by landmark? count patients under observation (last contact > lm)
    obs = pop & ((last_contact - rt).dt.days > lm)
    res[f"POP_landmark_{lm}d_at_risk_last_contact_after_landmark"] = int(obs.sum())
    res[f"POP_landmark_{lm}d_deaths_after_landmark"] = int((obs & ev & ((death - rt).dt.days > lm)).sum())

res["blank_death_meaning"] = ("TCIA page states only 'death date is available for 78 patients (anonymized with "
    "preserved time shift)'; it does not say blank = alive/censored. Clinical-data CSV has no vital-status column and "
    "no follow-up end date. Blank is therefore ambiguous (alive vs unknown).")
res["tcia_notes"] = {"first_fup": "~3 weeks after RT completion", "second_fup": "2-3 months after RT completion",
    "treated": "Burdenko NMRCN, 2014-2020", "followup_studies_per_patient": "1 to 8 (page); file has up to 10 columns",
    "tcia_page_idh": "114 available (101 neg, 13 pos); MGMT 94 (57 neg, 37 pos)"}
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps(res, indent=2, default=str))
print(json.dumps(res, indent=2, default=str))
