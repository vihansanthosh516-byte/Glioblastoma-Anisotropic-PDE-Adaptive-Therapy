"""Labels only: can CDKN2A RNA stand in for WGS homozygous loss in TCGA glioma? Exploratory. Counts for unused cohorts."""
import sys, csv, json, time, urllib.request
import numpy as np
import os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent.parent)  # paths below are relative to the project root
import integration_real_test as T
API = "https://www.cbioportal.org/api/"
def call(p, body=None):
    for k in range(4):
        try:
            r = urllib.request.Request(API + p, json.dumps(body).encode() if body else None, {"Content-Type": "application/json", "Accept": "application/json"})
            return json.load(urllib.request.urlopen(r, timeout=90))
        except Exception as e: err = e; time.sleep(4)
    raise err
def rna(i):
    x = call(f"molecular-profiles/{i}_rna_seq_v2_mrna/molecular-data/fetch", {"entrezGeneIds": [1029], "sampleListId": i + "_all"})
    return {r["sampleId"][:12]: np.log2(max(float(r["value"]), 0) + 1) for r in x if r["sampleId"].endswith("-01")}
def rep(n, u, y, t):
    a, b = u[y], u[~y]
    print(n, "n", len(y), "loss", int(y.sum()), "AUC", round(float(np.mean([(v < b).mean() + .5*(v == b).mean() for v in a])), 3), f"cut {t:.2f} Se", round(float((a <= t).mean()), 3), "Sp", round(float((b > t).mean()), 3))
g = rna("gbm_tcga_pan_can_atlas_2018"); l = rna("lgg_tcga_pan_can_atlas_2018")
G = [(g[r["pid"]], float(r["c"]) < .5) for r in csv.DictReader(open("output/integration_wgs_cdkn2a_2026-12-21.csv")) if r["pid"] in g and r["c"]]
u, y = np.array([a for a, _ in G]), np.array([b for _, b in G])
t = max(np.unique(u), key=lambda t: (u[y] <= t).mean() + (u[~y] > t).mean())
rep("GBM (cut chosen here)", u, y, t)
L = [(l[r[0][:12]], bool(r[1])) for r in T.labels() if r[0][:12] in l]
rep("LGG (same cut)", np.array([a for a, _ in L]), np.array([b for _, b in L]), t)
for f in ("325", "693"):
    p = f"data/external/cgga/CGGA.mRNAseq_{f}_clinical.20200506.txt"
    R = list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t")); k = [c for c in R[0] if "ensor" in c or c == "OS"]
    ok = [r for r in R if all(r[c] not in ("", "NA") for c in k)]
    print("CGGA", f, "rows", len(R), "with survival", len(ok), "deaths", sum(r[[c for c in k if "ensor" in c][0]] == "1" for r in ok), "GBM", sum("GBM" in r["Histology"] for r in ok), k)
    e = open(p.replace("_clinical", ".RSEM-genes")); e.readline(); print("  CDKN2A row present", any(x.startswith("CDKN2A\t") for x in e))
for i in ("gbm_cptac_2021", "difg_glass", "glioma_mskcc_2019"):
    print(i, [p["molecularProfileId"] for p in call(f"studies/{i}/molecular-profiles")])
for i, cn, rn in (("gbm_cptac_2021", "gistic", "mrna"), ("difg_glass", "cna", "rna_seq_mrna")):
    ids = [{x["patientId"] for x in call(f"molecular-profiles/{i}_{p}/molecular-data/fetch", {"entrezGeneIds": [1029], "sampleListId": i + "_all"})} for p in (cn, rn)]
    os_ = {x["patientId"] for x in call(f"studies/{i}/clinical-data?clinicalDataType=PATIENT&attributeId=OS_MONTHS&pageSize=100000")}
    print(i, "patients with DNA call and RNA:", len(ids[0] & ids[1]), "and survival:", len(ids[0] & ids[1] & os_))
