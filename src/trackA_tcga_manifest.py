"""A23-T: TCGA-GBM manifest for the one-time transfer test of the frozen CDKN2A rule.

Metadata only. Reads GDC file lists, sample type, FFPE flags, the primary diagnosis record's
prior_treatment and IDH1 R132 / IDH2 R172 hotspot calls (eligibility covariates). Never downloads
or reads RNA or copy-number values. Rules: paper/trackA_tcga_transfer_prereg_LOCKED_2026-12-28.md

    python src/trackA_tcga_manifest.py build   # writes output/trackA_tcga_manifest.json (refuses to overwrite)
    python src/trackA_tcga_manifest.py check   # rebuilds in memory and compares with the saved file
"""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import time
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "output/trackA_tcga_manifest.json"
GDC = "https://api.gdc.cancer.gov/"
PROJECT = "TCGA-GBM"
ASSAYS = {"rna": ("Gene Expression Quantification", "STAR - Counts"),
          "dna": ("Gene Level Copy Number", "ASCAT3")}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def post(endpoint, body):
    data = json.dumps(body).encode()
    for attempt in range(4):
        try:
            req = urllib.request.Request(GDC + endpoint, data=data, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=180) as r:
                out = json.load(r)["data"]
            require(out["pagination"]["total"] <= out["pagination"]["size"], "Result paging exceeded")
            return out["hits"]
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def digest(value):
    return sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()


def files(assay):
    dt, wf = ASSAYS[assay]
    flt = {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": PROJECT}},
        {"op": "=", "content": {"field": "data_type", "value": dt}},
        {"op": "=", "content": {"field": "analysis.workflow_type", "value": wf}}]}
    hits = post("files", {"filters": flt, "size": 5000, "fields":
        "file_id,version,file_size,md5sum,access,experimental_strategy,analysis.workflow_version,"
        "cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type"})
    by_sample = defaultdict(list)
    for h in hits:
        require(h["access"] == "open" and re.fullmatch("[a-f0-9]{32}", h["md5sum"]) and h["file_size"] > 0,
                "Unexpected file metadata")
        spec = {"uuid": h["file_id"], "bytes": h["file_size"], "md5": h["md5sum"], "version": h.get("version"),
                "workflow_version": h.get("analysis", {}).get("workflow_version"),
                "strategy": h.get("experimental_strategy")}
        samples = {s["submitter_id"] for c in h["cases"] for s in c["samples"] if s["sample_type"] == "Primary Tumor"}
        for s in samples:
            by_sample[s].append(spec)
    return by_sample


def clinical():
    hits = post("cases", {"filters": {"op": "=", "content": {"field": "project.project_id", "value": PROJECT}},
        "size": 2000, "fields": "submitter_id,samples.submitter_id,samples.is_ffpe,samples.portions.is_ffpe,"
        "diagnoses.prior_treatment,diagnoses.classification_of_tumor"})
    ffpe, prior = {}, {}
    for c in hits:
        for s in c.get("samples") or []:
            ffpe[s["submitter_id"]] = bool(s.get("is_ffpe")) or any(p.get("is_ffpe") for p in s.get("portions") or [])
        primary = [d for d in c.get("diagnoses") or [] if d.get("classification_of_tumor") == "primary"]
        prior[c["submitter_id"]] = [str(d.get("prior_treatment")) for d in primary]
    return ffpe, prior


def mutation_status():
    base = {"op": "=", "content": {"field": "project.project_id", "value": PROJECT}}
    called = post("cases", {"size": 2000, "fields": "submitter_id", "filters": {"op": "and", "content": [base,
        {"op": "=", "content": {"field": "summary.data_categories.data_category", "value": "Simple Nucleotide Variation"}}]}})
    occ = post("ssm_occurrences", {"size": 5000, "fields": "case.submitter_id,ssm.consequence.transcript.aa_change,"
        "ssm.consequence.transcript.gene.symbol", "filters": {"op": "and", "content": [
            {"op": "=", "content": {"field": "case.project.project_id", "value": PROJECT}},
            {"op": "in", "content": {"field": "ssm.consequence.transcript.gene.symbol", "value": ["IDH1", "IDH2"]}}]}})
    hot = set()
    for o in occ:
        for t in o["ssm"].get("consequence") or []:
            g, aa = t["transcript"].get("gene", {}).get("symbol"), t["transcript"].get("aa_change") or ""
            if (g == "IDH1" and aa.startswith("R132")) or (g == "IDH2" and aa.startswith("R172")):
                hot.add(o["case"]["submitter_id"])
    return {c["submitter_id"] for c in called}, hot


def build():
    rna, dna = files("rna"), files("dna")
    ffpe, prior = clinical()
    called, idh = mutation_status()
    flow, rows = Counter(), []
    for sample in sorted(rna.keys() & dna.keys()):
        case = sample[:12]
        flow["same_primary_sample"] += 1
        if len(rna[sample]) != 1 or len(dna[sample]) != 1:
            flow["excluded_more_than_one_file"] += 1; continue
        if ffpe.get(sample, False):
            flow["excluded_ffpe"] += 1; continue
        if any(v.lower() == "yes" for v in prior.get(case, [])):
            flow["excluded_prior_treatment"] += 1; continue
        if case not in called:
            flow["excluded_no_mutation_calls"] += 1; continue
        if case in idh:
            flow["excluded_idh_hotspot"] += 1; continue
        rows.append({"case_sha256": digest(case), "specimen_sha256": digest(sample), "alias_count": 1,
                     "rna": rna[sample][0], "dna": dna[sample][0]})
    by_case = Counter(r["case_sha256"] for r in rows)
    require(max(by_case.values()) == 1, "More than one sample per patient")
    require(all(not re.match("C3[LN]-", s) for s in rna), "Unexpected CPTAC identifier")
    flow["eligible"] = len(rows)
    pairs = [(r["rna"]["uuid"], r["dna"]["uuid"]) for r in rows]
    return {"source": GDC, "project": PROJECT, "assays": ASSAYS, "assay_values_read": False,
            "covariates_read": ["sample_type", "is_ffpe", "primary-record prior_treatment", "IDH1 R132/IDH2 R172 calls"],
            "flow": dict(flow), "manifest_sha256": digest(pairs),
            "cohorts": {"transfer": {"manifest_sha256": digest(pairs), "pairs": len(rows), "files": rows}}}


def main(op):
    data = build()
    if op == "build":
        with MANIFEST.open("x", encoding="utf-8") as f:
            json.dump(data, f, indent=1)
        print(json.dumps(data["flow"]), data["manifest_sha256"])
    elif op == "check":
        saved = json.loads(MANIFEST.read_text())
        require(saved["manifest_sha256"] == data["manifest_sha256"], "Live GDC metadata changed")
        print("Manifest unchanged", data["manifest_sha256"])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
