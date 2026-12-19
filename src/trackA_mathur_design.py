"""Metadata-only spatial design audit. Never load molecular matrices."""
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import openpyxl
import requests

URL="https://www.ebi.ac.uk/biostudies/files/S-EPMC10832360/NIHMS1950746-supplement-Table_S1.xlsx"
OUT=Path(__file__).resolve().parents[1]/"output/trackA_mathur_design_2026-12-19.json"


def audit():
    r=requests.get(URL,timeout=45)
    r.raise_for_status()
    digest=hashlib.sha256(r.content).hexdigest()
    if digest!="e8e7df0a51c3cfaedd8da54051d9386cb1f18b1ddac44e961380b96d75e1f00f":
        raise ValueError("Recheck workbook")
    wb=openpyxl.load_workbook(io.BytesIO(r.content),read_only=True,data_only=True)
    rows=wb["B. Sample information"].iter_rows(min_row=2,max_col=28,values_only=True)
    header=next(rows)
    if [header[i] for i in (0,1,11,13,17,27)]!=["ID","Patient","Dist","Purity","RNA-Seq","Estimated tumor nuclei (%)"]:
        raise ValueError("Unexpected schema")
    samples=[x for x in rows if x[1]]
    if len({x[0] for x in samples})!=len(samples):
        raise ValueError("Duplicate sample")
    def numeric(x):
        return isinstance(x,(float,int)) and np.isfinite(x)
    selected=[x for x in samples if x[17]=="Yes" and numeric(x[11]) and numeric(x[13])]
    if any(not 0<=x[11]<=1 or not 0<=x[13]<=1 for x in selected):
        raise ValueError("Range error")
    def rank_summary(idx):
        groups=[]
        for patient in sorted(set(x[1] for x in selected)):
            block=[(x[11],x[idx]) for x in selected if x[1]==patient and numeric(x[idx])]
            if len(block)<4:
                continue
            d,p=np.array(block).T
            mat=np.column_stack((np.ones(len(d)),d,p))
            if np.linalg.matrix_rank(mat)==3:
                groups.append((len(d),float(np.ptp(d)),float(1-np.corrcoef(d,p)[0,1]**2)))
        return dict(patients_with_residual_df=len(groups),samples_in_full_rank_groups=sum(x[0] for x in groups),
                    median_distance_range=float(np.median([x[1] for x in groups])),
                    smallest_fraction_distance_variance_after_adjustment=min(x[2] for x in groups))
    return dict(source=URL,sha256=digest,scope="Design only. No expression, CDKN2A, survival or model scores.",
        listed_samples=len(samples),listed_patients=len(set(x[1] for x in samples)),
        singleton_patients=sum(sum(x[1]==p for x in samples)==1 for p in set(x[1] for x in samples)),
        RNA_flag=sum(x[17]=="Yes" for x in samples),RNA_distance_purity=len(selected),
        independent_patients=len(set(x[1] for x in selected)),exome_purity=rank_summary(13),
        pathology_numeric_only=rank_summary(27),
        limits="Flagged RNA availability only. Rank does not establish precision or malignant-cell specificity.")


if __name__=="__main__":
    report=audit()
    OUT.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.loads(OUT.read_text()))
