"""Feasibility counts v2. IDs and covariates only; never reads outcome values.
Reads only listed columns (usecols); PFI/OS/event columns and Burdenko Response_* are never loaded.
"""
import json
from math import exp, sqrt
from pathlib import Path

import pandas as pd
import requests
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
CLIN = ROOT / "data" / "tcga_gbm_clinical.csv"
BUR = ROOT / "data" / "external" / "burdenko_clinical.csv"
OUT_JSON = ROOT / "output" / "integration_feasibility_v2_2026-12-12.json"
OUT_MD = ROOT / "paper" / "integration_feasibility_v2_2026-12-12.md"
G = "https://api.gdc.cancer.gov"
B = "https://www.cbioportal.org/api"
STUDY = "gbm_tcga_pan_can_atlas_2018"


def post(url, body):
    r = requests.post(url, json=body, timeout=180)
    r.raise_for_status()
    return r.json()


def get(url):
    r = requests.get(url, headers={"Accept": "application/json"}, timeout=180)
    r.raise_for_status()
    return r.json()


def min_hr(events, p=0.5, power=0.80, alpha=0.05):
    z = norm.ppf(1 - alpha / 2) + norm.ppf(power)
    return exp(z / sqrt(events * p * (1 - p)))


def power_row(n):
    a_at_risk = n * 0.88
    a_ev = a_at_risk * 0.85
    b_at_risk = n * 0.60
    b_ev = b_at_risk * 0.85
    return {"n": n,
            "A_3mo_landmark": {"at_risk": round(a_at_risk, 1), "events": round(a_ev, 1),
                               "minHR": round(min_hr(a_ev), 3) if a_ev > 0 else None},
            "B_6mo_landmark": {"at_risk": round(b_at_risk, 1), "events": round(b_ev, 1),
                               "minHR": round(min_hr(b_ev), 3) if b_ev > 0 else None}}


def gdc_files(data_type, workflow, extra=None):
    content = [{"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-GBM"}},
               {"op": "=", "content": {"field": "data_type", "value": data_type}},
               {"op": "=", "content": {"field": "analysis.workflow_type", "value": workflow}}]
    if extra:
        content.append(extra)
    res = post(f"{G}/files", {"filters": {"op": "and", "content": content},
                              "fields": "file_id,cases.submitter_id,cases.samples.sample_type,cases.samples.submitter_id",
                              "size": 10000})
    return res["data"]["hits"], res["data"]["pagination"]["total"]


out = {"rules": "IDs/covariates only; outcome columns never loaded (usecols)."}
cols = ["bcr_patient_barcode", "year_of_diagnosis", "radiation_any", "chemo_tmz", "CIMP"]
d = pd.read_csv(CLIN, dtype=str, usecols=cols)
d["pid"] = d["bcr_patient_barcode"]
out["cimp_value_counts"] = {k: int(v) for k, v in d["CIMP"].fillna("<blank>").value_counts().items()}
print("CIMP values", out["cimp_value_counts"])

# IDH via cBioPortal (same rule as v1)
seq = get(f"{B}/sample-lists/{STUDY}_sequenced/sample-ids")
seq_pat = {s[:12] for s in seq}
muts = post(f"{B}/molecular-profiles/{STUDY}_mutations/mutations/fetch?projection=SUMMARY",
            {"sampleListId": f"{STUDY}_sequenced", "entrezGeneIds": [3417, 3418]})
idh_pat = {m["patientId"][:12] for m in muts
           if m.get("mutationType") not in ("Silent", "Intron", "3'UTR", "5'UTR", "Splice_Region", "RNA", "IGR")}
d["sequenced"] = d.pid.isin(seq_pat)
d["idh_mut"] = d.pid.isin(idh_pat)
d["idh_wt"] = d.sequenced & ~d.idh_mut

yr = pd.to_numeric(d["year_of_diagnosis"], errors="coerce")
cimp = d["CIMP"].fillna("").str.strip().str.lower()
# non G-CIMP: nonblank and not containing "g-cimp" unless prefixed by "non"
is_gcimp = cimp.str.contains("g-cimp") & ~cimp.str.contains("non")
d["noncimp"] = (cimp != "") & ~is_gcimp
d["gcimp"] = is_gcimp
base = (yr >= 2005) & (d.radiation_any == "TRUE") & (d.chemo_tmz == "TRUE")
d["base"] = base

# GDC ASCAT3
hits, tot = gdc_files("Gene Level Copy Number", "ASCAT3")
ascat = {c["submitter_id"][:12] for h in hits for c in h["cases"]}
out["gdc_ascat3"] = {"files": len(hits), "total": tot, "cases": len(ascat)}

# GDC STAR counts, primary tumor
hits, tot = gdc_files("Gene Expression Quantification", "STAR - Counts",
                      {"op": "=", "content": {"field": "cases.samples.sample_type", "value": "Primary Tumor"}})
star = set()
for h in hits:
    for c in h["cases"]:
        if any(s.get("sample_type") == "Primary Tumor" for s in c.get("samples", [])):
            star.add(c["submitter_id"][:12])
out["gdc_star_primary"] = {"files": len(hits), "total_reported": tot, "tcga_gbm_cases_total": len(star),
                           "cases_in_clinical_csv": int(d.pid.isin(star).sum())}

d["ascat"] = d.pid.isin(ascat)
d["star"] = d.pid.isin(star)
strict = d[d.idh_wt & d.base & d.ascat]
strict_rna = strict[strict.star]
exp_extra = d[(~d.sequenced) & d.noncimp & d.base & d.ascat]
expanded = pd.concat([strict, exp_extra])
expanded_rna = expanded[expanded.star]
n = lambda x: int(x.pid.nunique())
out["counts"] = {
    "1_strict_idhwt_2005_RT_TMZ_ASCAT3": n(strict),
    "2_strict_plus_STAR_primary_RNA": n(strict_rna),
    "2b_all_tcga_gbm_cases_with_primary_STAR": len(star),
    "3_expanded_add_unsequenced_nonGCIMP": n(expanded),
    "3_added_cases": n(exp_extra),
    "3b_expanded_plus_STAR_primary_RNA": n(expanded_rna),
    "unsequenced_total_in_clinical": int((~d.sequenced).sum()),
    "unsequenced_gcimp_excluded_among_base_ascat": int(((~d.sequenced) & d.gcimp & d.base & d.ascat).sum()),
    "unsequenced_cimp_blank_excluded_among_base_ascat": int(((~d.sequenced) & (cimp == "") & d.base & d.ascat).sum()),
}
out["power_assumptions"] = {
    "test": "Schoenfeld, binary covariate prevalence 0.5, 80% power, two-sided alpha 0.05, unadjusted",
    "A": "landmark 3 mo after diagnosis; ~88% event-free at landmark; ~85% of those progress",
    "B": "landmark 6 mo; ~60% event-free at landmark (median PFS ~6-7 mo, Stupp 2005 6.9 mo); ~85% of those progress",
    "note": "planning estimates from published PFS shapes, not from this data"}
cohorts = {"strict_ASCAT3": n(strict), "strict_ASCAT3_RNA": n(strict_rna),
           "expanded_ASCAT3": n(expanded), "expanded_ASCAT3_RNA": n(expanded_rna)}
out["power"] = {k: power_row(v) for k, v in cohorts.items()}

# Burdenko: dates + IDH only
hdr = pd.read_csv(BUR, dtype=str, nrows=0).columns
fups = [c for c in hdr if c.startswith("Anonym") and c.endswith("_fup")]
b = pd.read_csv(BUR, dtype=str, usecols=["AnonymPatientID", "AnonymEnd of RT", "IDH1/2"] + fups)
pdate = lambda s: pd.to_datetime(s, format="%m/%d/%y", errors="coerce")
rt = pdate(b["AnonymEnd of RT"])
after = pd.concat([pdate(b[c]) > rt for c in fups], axis=1).any(axis=1)
idhneg = b["IDH1/2"].fillna("").str.lower() == "negative"
out["burdenko"] = {"rows": len(b), "RT_end_present": int(rt.notna().sum()), "IDH_negative": int(idhneg.sum()),
                   "RT_end_and_IDHneg_and_followup_after_RT": int((rt.notna() & idhneg & after).sum()),
                   "followup_date_columns": fups}
print(json.dumps(out["counts"], indent=1), out["burdenko"]["RT_end_and_IDHneg_and_followup_after_RT"])
OUT_JSON.write_text(json.dumps(out, indent=2, default=str))

c = out["counts"]
md = ["# Integration feasibility v2 (2026-12-12)", "",
      "IDs and covariates only; no outcome values read. Planning estimates, not results.", "",
      "## Counts", "",
      f"- TCGA-GBM strict (IDH-wt by cBioPortal IDH1/2, year>=2005, radiation_any TRUE, chemo_tmz TRUE, GDC ASCAT3): **{c['1_strict_idhwt_2005_RT_TMZ_ASCAT3']}**",
      f"- Strict + GDC STAR-Counts primary-tumor RNA: **{c['2_strict_plus_STAR_primary_RNA']}**",
      f"- All TCGA-GBM cases with primary-tumor STAR counts (GDC): {c['2b_all_tcga_gbm_cases_with_primary_STAR']}",
      f"- Expanded (strict + unsequenced-for-IDH non-G-CIMP): **{c['3_expanded_add_unsequenced_nonGCIMP']}** (+{c['3_added_cases']}); with STAR RNA: {c['3b_expanded_plus_STAR_primary_RNA']}",
      f"- Burdenko (RT end date, IDH negative, >=1 follow-up date after RT end): **{out['burdenko']['RT_end_and_IDHneg_and_followup_after_RT']}**", "",
      "Weakest points: IDH-wt = no nonsilent IDH1/2 mutation in a sequenced sample (same rule as v1). Non-G-CIMP is a methylation proxy for IDH-wt, not a direct call. "
      "Burdenko IDH 'negative' is as recorded.", "",
      "## Minimum detectable HR", "",
      "Schoenfeld, prevalence 0.5, 80% power, two-sided alpha 0.05, unadjusted.",
      "(A) 3-mo landmark: 88% event-free at landmark, 85% of those progress. (B) 6-mo landmark: 60% event-free (median PFS ~6-7 mo, Stupp 2005 6.9 mo), 85% progress. "
      "Assumptions from published PFS shapes, not from our data.", "",
      "| Cohort | n | A events | A min HR | B events | B min HR |", "|---|---|---|---|---|---|"]
for k, v in out["power"].items():
    md.append(f"| {k} | {v['n']} | {v['A_3mo_landmark']['events']} | {v['A_3mo_landmark']['minHR']} | {v['B_6mo_landmark']['events']} | {v['B_6mo_landmark']['minHR']} |")
OUT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
