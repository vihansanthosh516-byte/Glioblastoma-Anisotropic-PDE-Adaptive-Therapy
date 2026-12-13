"""Rebuild A23 metadata with positive specimen linkage and file integrity checks."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re
import time

from trackA_glutamate_metadata import gql
from trackA_cdkn2a_metadata import ASSAYS, STUDIES, OUT, GDC, post, linked_files, sample_metadata

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "output/trackA_a23_manifest.json"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(tuples):
    return sha256(json.dumps(tuples, separators=(",", ":")).encode()).hexdigest()


def retry(fn, *args):
    for index in range(4):
        try:
            return fn(*args)
        except OSError:
            if index == 3:
                raise
            time.sleep(2**index)


def metadata(ids, assay):
    dt, workflow = ASSAYS[assay]
    query = {"filters": {"op": "in", "content": {"field": "file_id", "value": sorted(ids)}},
             "fields": "file_id,version,file_size,md5sum,data_type,access,analysis.workflow_type,"
                       "analysis.workflow_version,file_name,experimental_strategy", "size": 1000}
    hits = retry(post, GDC, query)["data"]["hits"]
    require(len(hits) == len(ids) and {h["file_id"] for h in hits} == ids, "Missing file metadata")
    records = {}
    for h in hits:
        require(h["analysis"]["workflow_type"] == workflow and h["data_type"] == dt and
                h["access"] == "open" and re.fullmatch("[a-f0-9]{32}", h["md5sum"]) and
                h["file_size"] > 0, "Unexpected metadata")
        records[h["file_id"]] = {
            "uuid": h["file_id"], "bytes": h["file_size"], "md5": h["md5sum"],
            "version": h.get("version"), "workflow_version": h["analysis"].get("workflow_version"),
            "strategy": h["experimental_strategy"]
        }
    return records


def build():
    lock = json.loads(OUT.read_text())
    report = {"source": GDC, "assays": ASSAYS, "studies": STUDIES, "cohorts": {}}
    used = set()
    for cohort, study in STUDIES.items():
        original = retry(sample_metadata, study)
        # Reassemble all PDC rows instead of trusting last-row selection for repeated cases.
        bios = retry(gql, f'{{ biospecimenPerStudy(pdc_study_id:"{study}") {{ aliquot_submitter_id case_submitter_id sample_submitter_id sample_type }} }}', "biospecimenPerStudy")
        diagnoses = retry(gql, f'{{ clinicalMetadata(pdc_study_id:"{study}") {{ aliquot_submitter_id primary_diagnosis }} }}', "clinicalMetadata")
        gbm = {x["aliquot_submitter_id"] for x in diagnoses
               if x["primary_diagnosis"] in {"Glioblastoma", "Glioblastoma multiforme"}}
        all_primary = defaultdict(set)
        for b in bios:
            if b["sample_type"] == "Primary Tumor" and b["aliquot_submitter_id"] in gbm:
                all_primary[b["case_submitter_id"]].update(s.strip() for s in b["sample_submitter_id"].split(","))
        require(all_primary.keys() == original.keys(), "Inconsistent primary roster")
        cases = {cid: ",".join(sorted(s)) for cid,s in all_primary.items()}
        links = {a: retry(linked_files, cases, a) for a in ASSAYS}
        roster = defaultdict(lambda: defaultdict(list))
        for key in links["rna"].keys() & links["dna"].keys():
            if all(len(links[a][key]) == 1 for a in ASSAYS):
                pair = tuple(next(iter(links[a][key])) for a in ("rna", "dna"))
                roster[key[0]][pair].append(key[1])
        pairs = {cid: next(iter(r)) for cid,r in roster.items() if len(r) == 1}
        # Preserve the original manifest, including exclusions, even if extra primary rows exist.
        original_pairs = {cid: p for cid,p in pairs.items()
                          if set(roster[cid][p]) & {s.strip() for s in original[cid].split(",")}}
        if MANIFEST.exists():
            # Service response order may change. The immutable digest below verifies membership.
            pinned = json.loads(MANIFEST.read_text())["cohorts"][cohort]["files"]
            keep = {f["case_sha256"] for f in pinned}
            original_pairs = {cid:p for cid,p in pairs.items() if digest(cid) in keep}
        outside = set(pairs) - set(original_pairs)
        pairs = original_pairs
        fingerprint = digest([(cid, *pairs[cid]) for cid in sorted(pairs)])
        require(fingerprint == lock["cohorts"][cohort]["manifest_sha256"], "Case-file digest mismatch")
        reasons = Counter()
        for cid in sorted(set(cases) - set(pairs)):
            keys = [{k for k in links[a] if k[0] == cid} for a in ("rna","dna")]
            reason = ("additional primary outside locked roster" if cid in outside else
                      "no matched RNA" if not keys[0] else "no matched DNA" if not keys[1] else
                      "no shared primary specimen" if not keys[0] & keys[1] else "ambiguous linkage")
            reasons[reason] += 1
        files = {a: metadata({p[i] for p in pairs.values()},a) for i,a in enumerate(("rna","dna"))}
        rows = []
        for cid, (rid,did) in sorted(pairs.items()):
            specimens = sorted(roster[cid][rid,did])
            keys = {cid,rid,did,*specimens,files["rna"][rid]["md5"],files["dna"][did]["md5"]}
            require(not used & keys, "Repeated patient, specimen, file or digest")
            used.update(keys)
            rows.append({"case_sha256": digest(cid), "specimen_sha256": digest(specimens),
                         "alias_count": len(specimens), "rna": files["rna"][rid], "dna": files["dna"][did]})
        report["cohorts"][cohort] = {"manifest_sha256": fingerprint, "primary": len(cases),
            "excluded": dict(reasons), "pairs": len(rows), "files": rows}
    report["cross_cohort_overlap"] = 0
    report["assay_values_read"] = False
    return report


if __name__ == "__main__":
    result = build()
    print({k: (v["pairs"], v["excluded"]) for k,v in result["cohorts"].items()})
    MANIFEST.write_text(json.dumps(result, indent=2)+"\n")
