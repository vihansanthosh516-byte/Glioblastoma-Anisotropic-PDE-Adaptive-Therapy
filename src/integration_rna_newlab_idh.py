"""CPTAC GBM has no IDH field on cBioPortal. Read it from the same study's mutation calls: IDH1 R132 or IDH2 R172 = mutant, other sequenced samples = wild type.
Adds one field (IDH_FROM_MUTATIONS) to data/external/integration_rna_newlab.json. Field reading only; no survival field."""
import json

from integration_rna_newlab_fetch import OUT, call

S = "gbm_cptac_2021"
J = json.loads(OUT.read_text())
seq = call(f"sample-lists/{S}_sequenced/sample-ids")
mut = call(f"molecular-profiles/{S}_mutations/mutations/fetch?projection=DETAILED", {"entrezGeneIds": [3417, 3418], "sampleListId": S + "_sequenced"})
print("sequenced", len(seq), [(m["sampleId"], m["entrezGeneId"], m["proteinChange"]) for m in mut])
hot = {m["sampleId"] for m in mut if (m["entrezGeneId"], m["proteinChange"][:4]) in ((3417, "R132"), (3418, "R172"))}
J[S]["clin"]["IDH_FROM_MUTATIONS"] = {s: "IDHmut" if s in hot else "IDHwt" for s in seq}
OUT.write_text(json.dumps(J))
print("mutant", len(hot))
