"""A23-P: CPTAC non-brain manifest for a one-time pan-cancer test of an RNA CDKN2A-loss rule.

Metadata only. Reads GDC file lists, project, disease type, primary site, sample type, FFPE flags and
the primary diagnosis record's prior_treatment. Never downloads or reads RNA or copy-number values.
Patients in the spent A23 CPTAC GBM manifest are excluded by case hash.

    python src/trackA_pancan_manifest.py build   # writes output/trackA_pancan_manifest.json (refuses to overwrite)
    python src/trackA_pancan_manifest.py check   # rebuilds in memory and compares with the saved file
"""
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
import sys

from trackA_tcga_manifest import post, digest, require

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "output/trackA_pancan_manifest.json"
SPENT = ROOT / "output/trackA_a23_manifest.json"
GDC = "https://api.gdc.cancer.gov/"
PROJECTS = ["CPTAC-3", "CPTAC-2"]
ASSAYS = {"rna": ("Gene Expression Quantification", "STAR - Counts"),
          "dna": ("Gene Level Copy Number", "AscatNGS")}
BRAIN = {"Gliomas", "Neuroepithelial Neoplasms"}


def files(assay):
    dt, wf = ASSAYS[assay]
    flt = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": PROJECTS}},
        {"op": "=", "content": {"field": "data_type", "value": dt}},
        {"op": "=", "content": {"field": "analysis.workflow_type", "value": wf}}]}
    hits = post("files", {"filters": flt, "size": 20000, "fields":
        "file_id,version,file_size,md5sum,access,experimental_strategy,analysis.workflow_version,"
        "cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type"})
    by_sample = defaultdict(list)
    for h in hits:
        require(h["access"] == "open" and re.fullmatch("[a-f0-9]{32}", h["md5sum"]) and h["file_size"] > 0,
                "Unexpected file metadata")
        spec = {"uuid": h["file_id"], "bytes": h["file_size"], "md5": h["md5sum"], "version": h.get("version"),
                "workflow_version": h.get("analysis", {}).get("workflow_version"),
                "strategy": h.get("experimental_strategy")}
        for c in h["cases"]:
            for s in c.get("samples") or []:
                if s.get("sample_type") == "Primary Tumor":
                    by_sample[(c["submitter_id"], s["submitter_id"])].append(spec)
    return by_sample


def clinical():
    hits = post("cases", {"filters": {"op": "in", "content": {"field": "project.project_id", "value": PROJECTS}},
        "size": 20000, "fields": "submitter_id,project.project_id,disease_type,primary_site,samples.submitter_id,"
        "samples.is_ffpe,samples.portions.is_ffpe,diagnoses.prior_treatment,diagnoses.classification_of_tumor"})
    info = {}
    for c in hits:
        ffpe = {s["submitter_id"]: bool(s.get("is_ffpe")) or any(p.get("is_ffpe") for p in s.get("portions") or [])
                for s in c.get("samples") or []}
        primary = [d for d in c.get("diagnoses") or [] if d.get("classification_of_tumor") in ("primary", None)]
        info[c["submitter_id"]] = {"project": c["project"]["project_id"], "disease": c.get("disease_type"),
            "site": c.get("primary_site"), "ffpe": ffpe, "prior": [str(d.get("prior_treatment")) for d in primary]}
    return info


def build():
    rna, dna = files("rna"), files("dna")
    info = clinical()
    spent = {f["case_sha256"] for c in json.loads(SPENT.read_text())["cohorts"].values() for f in c["files"]}
    flow, cand = Counter(), defaultdict(list)
    for key in sorted(rna.keys() & dna.keys()):
        case, sample = key
        c = info.get(case)
        flow["same_primary_sample"] += 1
        if c is None:
            flow["excluded_no_case_record"] += 1; continue
        if c["disease"] in BRAIN or (c["site"] or "").lower().startswith("brain"):
            flow["excluded_brain_spent_family"] += 1; continue
        if digest(case) in spent:
            flow["excluded_in_spent_a23"] += 1; continue
        if len(rna[key]) != 1 or len(dna[key]) != 1:
            flow["excluded_more_than_one_file"] += 1; continue
        if c["ffpe"].get(sample, False):
            flow["excluded_ffpe"] += 1; continue
        if any(v.lower() == "yes" for v in c["prior"]):
            flow["excluded_prior_treatment"] += 1; continue
        cand[case].append(sample)
    # A patient may carry several sample aliases that point to the same RNA and DNA files (as in A23).
    # Keep the patient only when all aliases resolve to one distinct RNA/DNA file pair.
    owners = defaultdict(set)
    for case, samples in cand.items():
        for smp in samples:
            for f in (rna[(case, smp)][0], dna[(case, smp)][0]):
                owners[f["uuid"]].add(case)
                owners[f["md5"]].add(case)  # identical file content under two patients is not trusted
    rows, per_disease = [], Counter()
    for case in sorted(cand):
        pairs_c = {(rna[(case, smp)][0]["uuid"], dna[(case, smp)][0]["uuid"]) for smp in cand[case]}
        if len(pairs_c) != 1:
            flow["excluded_patient_with_several_distinct_pairs"] += 1; continue
        r0, d0 = next(iter(pairs_c))
        smp0 = sorted(cand[case])[0]
        if any(len(owners[u]) > 1 for u in (r0, d0, rna[(case, smp0)][0]["md5"], dna[(case, smp0)][0]["md5"])):
            flow["excluded_file_shared_across_patients"] += 1; continue
        sample = sorted(cand[case])[0]
        d = info[case]["disease"]
        per_disease[d] += 1
        rows.append({"case_sha256": digest(case), "specimen_sha256": digest(sorted(cand[case])),
                     "alias_count": len(cand[case]),
                     "project": info[case]["project"], "disease_type": d, "primary_site": info[case]["site"],
                     "rna": rna[(case, sample)][0], "dna": dna[(case, sample)][0]})
    used = Counter(x for r in rows for x in (r["rna"]["uuid"], r["dna"]["uuid"], r["rna"]["md5"], r["dna"]["md5"]))
    require(max(used.values()) == 1, "Repeated file or digest across patients")
    require(not any(r["case_sha256"] in spent for r in rows), "Spent patient in test list")
    flow["eligible"] = len(rows)
    pairs = [(r["rna"]["uuid"], r["dna"]["uuid"]) for r in rows]
    return {"source": GDC, "projects": PROJECTS, "assays": ASSAYS, "assay_values_read": False,
            "covariates_read": ["project", "disease_type", "primary_site", "sample_type", "is_ffpe",
                                "primary-record prior_treatment"],
            "flow": dict(flow), "per_disease": dict(per_disease.most_common()), "manifest_sha256": digest(pairs),
            "cohorts": {"pancan": {"manifest_sha256": digest(pairs), "pairs": len(rows), "files": rows}}}


def main(op):
    data = build()
    if op == "build":
        with MANIFEST.open("x", encoding="utf-8") as f:
            json.dump(data, f, indent=1)
        print(json.dumps(data["flow"]), json.dumps(data["per_disease"]), data["manifest_sha256"])
    elif op == "check":
        saved = json.loads(MANIFEST.read_text())
        require(saved["manifest_sha256"] == data["manifest_sha256"], "Live GDC metadata changed")
        print("Manifest unchanged", data["manifest_sha256"])
    elif op == "dry":
        print(json.dumps(data["flow"]), json.dumps(data["per_disease"]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
