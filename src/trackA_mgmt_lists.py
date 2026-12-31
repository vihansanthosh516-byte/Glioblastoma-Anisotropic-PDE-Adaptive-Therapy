"""Track A MGMT: freeze cohort lists from the STP27 label file (no RNA read).

Rules: primary tumour, IDH1 R132 / IDH2 R172 hotspot excluded (GDC mutation calls; patients without
mutation calls are kept and flagged), one sample per patient (lexicographically first labelled sample;
never chosen by label). Role: TCGA-GBM = development (54 TCGA patients were used once for a single-gene
MGMT RNA check by Integration); CPTAC GBM = external test.

    python src/trackA_mgmt_lists.py build   # writes output/trackA_mgmt_lists.json (refuses to overwrite)
"""
from collections import Counter
import json
from pathlib import Path
import sys

from trackA_tcga_manifest import post, digest

ROOT = Path(__file__).resolve().parents[1]
LABELS = ROOT / "output/trackA_mgmt_labels.json"
OUT = ROOT / "output/trackA_mgmt_lists.json"
PROJ = {"tcga_gbm": "TCGA-GBM", "cptac_gbm": "CPTAC-3"}
ROLE = {"tcga_gbm": "development", "cptac_gbm": "test"}


def idh(project, cases):
    called = post("cases", {"size": 20000, "fields": "submitter_id", "filters": {"op": "and", "content": [
        {"op": "=", "content": {"field": "project.project_id", "value": project}},
        {"op": "=", "content": {"field": "summary.data_categories.data_category", "value": "Simple Nucleotide Variation"}}]}})
    occ = post("ssm_occurrences", {"size": 20000, "fields": "case.submitter_id,ssm.consequence.transcript.aa_change,"
        "ssm.consequence.transcript.gene.symbol", "filters": {"op": "and", "content": [
            {"op": "=", "content": {"field": "case.project.project_id", "value": project}},
            {"op": "in", "content": {"field": "ssm.consequence.transcript.gene.symbol", "value": ["IDH1", "IDH2"]}}]}})
    hot = set()
    for o in occ:
        for t in o["ssm"].get("consequence") or []:
            g, aa = t["transcript"].get("gene", {}).get("symbol"), t["transcript"].get("aa_change") or ""
            if (g == "IDH1" and aa.startswith("R132")) or (g == "IDH2" and aa.startswith("R172")):
                hot.add(o["case"]["submitter_id"])
    return {c["submitter_id"] for c in called}, hot


def build():
    lab = json.loads(LABELS.read_text())
    out = {"labels_sha256": digest(lab["cohorts"]), "rna_values_read": False, "cohorts": {}}
    for name, c in lab["cohorts"].items():
        called, hot = idh(PROJ[name], {r["case"] for r in c["rows"]})
        flow, keep = Counter(), {}
        for r in sorted(c["rows"], key=lambda r: (r["case"], r["sample"])):
            if r["case"] in keep:
                flow["extra_sample_dropped"] += 1; continue
            if r["case"] in hot:
                flow["excluded_idh_hotspot"] += 1; keep[r["case"]] = None; continue
            keep[r["case"]] = dict(r, mutation_calls=r["case"] in called)
        rows = [r for r in keep.values() if r]
        flow.update(patients=len(rows), methylated=sum(r["label"] for r in rows),
                    unmethylated=sum(1 - r["label"] for r in rows), no_mutation_calls=sum(not r["mutation_calls"] for r in rows))
        out["cohorts"][name] = {"role": ROLE[name], "flow": dict(flow),
                                "list_sha256": digest([(r["case"], r["rna_uuid"], r["label"]) for r in rows]), "rows": rows}
        print(name, ROLE[name], dict(flow))
    return out


if __name__ == "__main__":
    if (sys.argv[1:] or [""])[0] != "build":
        raise SystemExit(__doc__)
    d = build()
    with OUT.open("x", encoding="utf-8") as f:
        json.dump(d, f, indent=1)
