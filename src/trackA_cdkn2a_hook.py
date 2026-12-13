"""Audit assay availability in published GBM tables only. No Track A scores or molecular values."""
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import openpyxl
import requests

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10010007.1/13073_2023_1165_MOESM1_ESM.xlsx"
OUT = Path(__file__).resolve().parents[1]/"output/trackA_clinical_hook_2026-12-13.json"


def audit():
    response = requests.get(URL, timeout=45)
    response.raise_for_status()
    digest = sha256(response.content).hexdigest()
    if digest != "acd8809dc2e886120bc75f77a496a0b9a5b23cbe93a17cd94dfb3c13c4dd0c54":
        raise ValueError("Supplement changed")
    w = openpyxl.load_workbook(BytesIO(response.content), read_only=True, data_only=True)
    src = list(w["Table S3"].iter_rows(min_row=2, max_col=2, values_only=True))
    method = dict(src)
    if len(src) != len(method) or not all(method):
        raise ValueError("Bad CNA IDs")
    sheet = w["Table S1"].iter_rows(min_row=2, max_col=37, values_only=True)
    header = next(sheet)
    rows = [dict(zip(header,r)) for r in sheet if r[0] in method]
    if Counter(r["sample ID"] for r in rows) != Counter(method.keys()):
        raise ValueError("Ambiguous clinical linkage")
    def no_dna(r):
        return all(r[k] is None for k in ("Tissue WES","Tissue GliomaSCAN","DNAseq availability"))
    subset = [r for r in rows if method[r["sample ID"]] == "RNA-seq"]
    if not all(no_dna(r) == (method[r["sample ID"]] == "RNA-seq") for r in rows):
        raise ValueError("CNA provenance and DNA inventory disagree")
    return dict(publication="https://doi.org/10.1186/s13073-023-01165-8", source=URL, sha256=digest,
                link="S3 ID to S1 sample ID, unique within matched specimens",
                units="specimens", matched=len(rows), cna_source=dict(Counter(method.values())),
                tissue_rna_without_listed_dna=sum(r["Tissue RNAseq"]=="o" and no_dna(r) for r in subset),
                initial_nonsecondary_gbm=sum(r["Pathology"]=="GBM" and r["Initial/Recur"]=="i" and
                                             r["Secondary GBM"]=="no" for r in subset),
                main_cohort=sum(r["Main cohort (n = 69)"]=="yes" for r in subset),
                limit="Unlisted tumor sequencing does not establish absent DNA material or feasibility of later testing.")


if __name__=="__main__":
    OUT.write_text(json.dumps(audit(),indent=2)+"\n")
