"""Feasibility counts only. Reads IDs and covariates; never outcome values.
Usage: python integration_feasibility.py headers   -> print column names only
       python integration_feasibility.py run
"""
import csv, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CLIN = ROOT / "data" / "tcga_gbm_clinical.csv"
EXPR = ROOT / "data" / "tcga_gbm_expression.tsv"
BUR = ROOT / "data" / "external" / "burdenko_clinical.csv"

if len(sys.argv) > 1 and sys.argv[1] == "headers":
    for f in (CLIN, BUR):
        with open(f, encoding="utf-8-sig", newline="") as fh:
            r = csv.reader(fh)
            h = next(r)
            n = sum(1 for _ in r)
        print(f.name, "rows", n)
        print(h)
    with open(EXPR, encoding="utf-8") as fh:
        h = fh.readline().rstrip("\n").split("\t")
    print(EXPR.name, "ncols", len(h), h[:3])

if len(sys.argv) > 1 and sys.argv[1] == "peek":
    import pandas as pd
    from collections import Counter
    d = pd.read_csv(CLIN, dtype=str)
    print(d["sample"].head(3).tolist(), d["bcr_patient_barcode"].head(3).tolist())
    for c in ["Disease_Name","sample_type","year_of_diagnosis","radiation_therapy","radiation_any","radiation_adjuvant","chemo_therapy","chemo_tmz","chemo_adjuvant_tmz","therapy","prior_glioma","previously_treated","tmz_chemoradiation_standard"]:
        v = d[c].fillna("<blank>")
        cnt = Counter(v)
        print(c, dict(cnt.most_common(12)) if len(cnt) < 40 else f"{len(cnt)} distinct")
    print("PFI present:", d["PFI"].notna().sum(), "of", len(d), " PFI_time present:", d["PFI_time"].notna().sum())
    print("unique patients:", d["bcr_patient_barcode"].nunique())
    b = pd.read_csv(BUR, dtype=str)
    print(b[["IDH1/2","MGMT"]].fillna("<blank>").apply(lambda s: dict(Counter(s))).to_dict())
    print(b[["AnonymEnd of RT","Anonym1st_fup","AnonymDate of surgery"]].head(4).to_dict("list"))


def _post(url, body):
    import requests
    r = requests.post(url, json=body, timeout=120)
    r.raise_for_status()
    return r.json()


def _get(url):
    import requests
    r = requests.get(url, headers={"Accept": "application/json"}, timeout=120)
    r.raise_for_status()
    return r.json()


def schoenfeld_min_hr(events, p, power=0.80, alpha=0.05):
    """Min detectable HR for binary covariate, prevalence p, 1:1 allocation not assumed:
    d = (za+zb)^2 / (p(1-p) (ln HR)^2)  -> HR = exp((za+zb)/sqrt(d p (1-p)))"""
    from math import exp, sqrt
    from scipy.stats import norm
    z = norm.ppf(1 - alpha / 2) + norm.ppf(power)
    return exp(z / sqrt(events * p * (1 - p)))


if len(sys.argv) > 1 and sys.argv[1] == "run":
    import pandas as pd
    out = {"rules": "IDs/covariates only; no outcome values read (PFI presence count only)."}
    d = pd.read_csv(CLIN, dtype=str)
    d["pid"] = d["bcr_patient_barcode"]
    steps = []
    def rec(name, df, note=""):
        steps.append({"step": name, "n": int(df["pid"].nunique()), "note": note})
        print(name, df["pid"].nunique(), note)
    rec("1 TCGA-GBM cases in clinical csv", d)

    # 2 IDH via cBioPortal
    B = "https://www.cbioportal.org/api"
    study = "gbm_tcga_pan_can_atlas_2018"
    seq = _get(f"{B}/sample-lists/{study}_sequenced/sample-ids")
    seq_pat = {s[:12] for s in seq}
    muts = _post(f"{B}/molecular-profiles/{study}_mutations/mutations/fetch?projection=SUMMARY",
                 {"sampleListId": f"{study}_sequenced", "entrezGeneIds": [3417, 3418]})
    idh_pat, idh_detail = set(), {}
    for m in muts:
        if m.get("mutationType") in ("Silent", "Intron", "3'UTR", "5'UTR", "Splice_Region", "RNA", "IGR"):
            continue
        idh_pat.add(m["patientId"][:12])
        idh_detail.setdefault(m["keyword"] if m.get("keyword") else m["proteinChange"], 0)
        idh_detail[m["keyword"] if m.get("keyword") else m["proteinChange"]] += 1
    out["idh"] = {"cbio_sequenced_samples": len(seq), "sequenced_patients": len(seq_pat),
                  "idh_mutant_patients_all_clinical": len(idh_pat & set(d.pid)), "variant_counts": idh_detail}
    d["sequenced"] = d.pid.isin(seq_pat)
    d["idh_mut"] = d.pid.isin(idh_pat)
    print("sequenced in clinical:", int(d.sequenced.sum()), "IDH-mut:", int(d.idh_mut.sum()))
    d2 = d[d.sequenced & ~d.idh_mut]
    rec("2 IDH-wildtype (sequenced, no IDH1/2 nonsilent mutation)", d2,
        f"unsequenced/unknown IDH excluded: {int((~d.sequenced).sum())}; IDH-mutant: {int(d.idh_mut.sum())}")

    # 3 year
    yr = pd.to_numeric(d2["year_of_diagnosis"], errors="coerce")
    out["year_field"] = {"field": "year_of_diagnosis", "missing_in_step2": int(yr.isna().sum())}
    d3 = d2[yr >= 2005]
    rec("3 year of diagnosis >= 2005", d3, f"missing year: {int(yr.isna().sum())}")

    # 4 RT/TMZ documented
    cnt = lambda c: {k: int(v) for k, v in d3[c].fillna("<blank>").value_counts().items()}
    out["rt_tmz_fields_in_step3"] = {c: cnt(c) for c in ["radiation_any", "radiation_adjuvant", "chemo_tmz", "chemo_adjuvant_tmz", "radiation_therapy", "chemo_therapy"]}
    d4 = d3[d3.radiation_any.notna() & d3.chemo_tmz.notna()]
    rec("4 RT (radiation_any) and TMZ (chemo_tmz) documented (non-blank)", d4)
    strict = d3[(d3.radiation_any == "TRUE") & (d3.chemo_tmz == "TRUE")]
    out["step4_strict_both_TRUE"] = int(strict.pid.nunique())
    print("strict both TRUE (sensitivity, not in cascade):", out["step4_strict_both_TRUE"])

    # 5 GDC ASCAT3
    G = "https://api.gdc.cancer.gov"
    flt = {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-GBM"}},
        {"op": "=", "content": {"field": "data_type", "value": "Gene Level Copy Number"}},
        {"op": "=", "content": {"field": "analysis.workflow_type", "value": "ASCAT3"}}]}
    res = _post(f"{G}/files", {"filters": flt, "fields": "cases.submitter_id,file_id", "size": 5000})
    hits = res["data"]["hits"]
    ascat = {c["submitter_id"][:12] for h in hits for c in h["cases"]}
    out["gdc_ascat3"] = {"files": len(hits), "total_reported": res["data"]["pagination"]["total"], "cases": len(ascat)}
    print("GDC ASCAT3 files", len(hits), "cases", len(ascat))
    d5 = d4[d4.pid.isin(ascat)]
    rec("5 has GDC ASCAT3 gene-level CN", d5)

    # 6 CPTAC overlap
    import json as _j
    meta = _j.loads((ROOT / "output" / "trackA_cdkn2a_metadata_2026-12-11.json").read_text())
    cpt_ids = [str(x) for x in _j.dumps(meta).split('"') if x.startswith(("C3L", "C3N"))]
    cp = _post(f"{G}/cases", {"filters": {"op": "and", "content": [
        {"op": "=", "content": {"field": "project.project_id", "value": "CPTAC-3"}},
        {"op": "in", "content": {"field": "submitter_id", "value": list(d5.pid)}}]}, "size": 1000, "fields": "submitter_id"})
    # also: CPTAC-3 GBM cases by case id format and any TCGA alias
    cp2 = _post(f"{G}/cases", {"filters": {"op": "and", "content": [
        {"op": "=", "content": {"field": "project.project_id", "value": "CPTAC-3"}},
        {"op": "=", "content": {"field": "primary_site", "value": "Brain"}}]}, "size": 1000, "fields": "submitter_id"})
    cpt_brain = [h["submitter_id"] for h in cp2["data"]["hits"]]
    out["cptac_check"] = {"ids_in_metadata_json": len(cpt_ids),
                          "tcga_ids_found_as_CPTAC-3_submitter_ids_in_GDC": cp["data"]["pagination"]["total"],
                          "cptac3_brain_cases_gdc": len(cpt_brain),
                          "cptac3_id_prefixes": sorted({x[:3] for x in cpt_brain}),
                          "any_tcga_prefix_in_cptac3_brain": any(x.startswith("TCGA") for x in cpt_brain),
                          "note": "metadata json holds counts only, no case IDs; PDC000204/446 are CPTAC-3 (C3L/C3N-ID) cohorts; no shared aliquot map found"}
    print(out["cptac_check"])
    d6 = d5[~d5.pid.isin(cpt_brain)]
    rec("6 not in CPTAC (no ID overlap)", d6)

    # 7 RNA
    with open(EXPR, encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
    rna_pat = {c[:12] for c in cols}
    d7 = d6[d6.pid.isin(rna_pat)]
    out["rna_patients_in_file"] = len(rna_pat)
    rec("7 has RNA-seq in expression tsv", d7)

    # 8 PFI presence
    d8 = d7[d7["PFI"].notna()]
    rec("8 PFI field present (presence only)", d8)

    # power
    def power_tab(n):
        res = {}
        for frac in (0.85, 0.90):
            ev = n * frac
            res[f"events_{int(frac*100)}pct"] = round(ev, 1)
            for p in (0.45, 0.55):
                res[f"minHR_p{p}_ev{int(frac*100)}"] = round(schoenfeld_min_hr(ev, p), 3)
        return res
    out["power"] = {"with_RNA_requirement(step8)": {"n": int(d8.pid.nunique()), **power_tab(d8.pid.nunique())},
                    "without_RNA_requirement(step5/6)": {"n": int(d6.pid.nunique()), **power_tab(d6.pid.nunique())},
                    "assumption": "85-90% of GBM patients progress (literature); no event indicators read; Schoenfeld, 80% power, 2-sided alpha .05, binary CDKN2A zero-copy, unadjusted"}
    print(out["power"])

    # Burdenko
    b = pd.read_csv(BUR, dtype=str)
    pdate = lambda s: pd.to_datetime(s, format="%m/%d/%y", errors="coerce")
    rt = pdate(b["AnonymEnd of RT"])
    fups = [c for c in b.columns if c.startswith("Anonym") and c.endswith("_fup")]
    after = pd.concat([pdate(b[c]) > rt for c in fups], axis=1).any(axis=1)
    idh = b["IDH1/2"].fillna("<blank>")
    out["burdenko"] = {"rows": len(b), "unique_ids": int(b.AnonymPatientID.nunique()), "RT_end_date_present": int(rt.notna().sum()),
                       "IDH_negative": int((idh == "negative").sum()), "IDH_positive": int((idh == "positive").sum()),
                       "IDH_blank": int((idh == "<blank>").sum()),
                       "MGMT_present_nonblank": int(b["MGMT"].notna().sum()),
                       "MGMT_values_negative_positive_only": int(b["MGMT"].isin(["negative", "positive"]).sum()),
                       "followup_date_after_RT_end": int(after.sum()),
                       "RT_end_and_followup_after": int((rt.notna() & after).sum()),
                       "followup_date_columns": fups}
    print(out["burdenko"])
    out["cascade"] = steps
    (ROOT / "output" / "integration_feasibility_2026-12-12.json").write_text(json.dumps(out, indent=2, default=str))
