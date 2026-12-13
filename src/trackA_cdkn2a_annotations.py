"""Post-test descriptive annotations for the frozen A23-R cohort.

Inventory uses only the publication tables and locked manifest. The summary additionally uses
the previously saved decision and reference arrays. No raw assay access, fitting or selection.
"""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re

import numpy as np
import openpyxl

from trackA_cdkn2a_workload import OUT, check, interval
from trackA_cdkn2a_readback import verify


SOURCE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC11337243/"
SHEETS = {
    "NIHMS2007314-supplement-2.xlsx": "e2a366404c9f6bc694dd73ba86318898a40a0bbffda6dea05c6fe7fa8a4638de",
    "NIHMS2007314-supplement-6.xlsx": "4b9c331966354944a9c658e2ba89c700acecb70c218ddf9aa6d8c437c395e163"
}
CLINICAL = "idh1_r132h_mut_status"
MUTATION = "idh1_somatic_table"
REVIEW = "expert_path_review"
SUBGROUPS = {CLINICAL: ("Negative", "Positive", "Not Performed", "Missing"),
             MUTATION: ("Missense", "Blank"),
             REVIEW: ("PASS", "FAIL")}


def digest(v):
    return sha256(json.dumps(v, separators=(",", ":")).encode()).hexdigest()


def link_parents(case, parents, target):
    # The authors abbreviate additional parent aliases as a comma followed by -NN.
    labels = sorted(s.strip() if not s.strip().startswith("-") else case + s.strip()
                    for s in parents.split(","))
    check(len(set(labels)) == len(labels) and
          all(s.startswith(case + "-") and re.fullmatch(r"-\d\d", s[len(case):]) for s in labels),
          "Unrecognized primary parent ID")
    if digest(labels) == target["specimen_sha256"]:
        return "exact_parents"
    # A pooled primary row can list more parent pieces than the GDC-matched alias set.
    if target["alias_count"] < len(labels) and any(
            digest(list(s)) == target["specimen_sha256"] for s in combinations(labels, target["alias_count"])):
        return "parents_contain_all_locked_aliases"
    return "patient_only_parent_mismatch"


def load_annotations(folder, roster):
    for name, expected in SHEETS.items():
        check(sha256((folder/name).read_bytes()).hexdigest() == expected, "Source table changed")
    clinical, somatic = [openpyxl.load_workbook(folder/name, read_only=True, data_only=True)
                         for name in SHEETS]
    try:
        # Only the IDH1 annotation row from Table S5 is used.
        tab = somatic["somatic_alteration_smg"]
        columns = next(tab.values)[1:]
        marker = [row[1:] for row in tab.values if row[0] == "IDH1"]
        check(len(marker) == 1 and len(columns) == len(set(columns)), "Ambiguous IDH1 result")
        annotated = dict(zip(columns, marker[0], strict=True))
        rows = clinical["clinical_data"].values
        fields = list(next(rows))
        result, outside = {}, Counter()
        for row in rows:
            if row[fields.index("sample_type")] != "CPTAC Pro. Primary Tumor":
                continue
            cid = row[fields.index("case_id")]
            cohort = row[fields.index("cohort")].lower()
            key = (cohort, digest(cid))
            if key not in roster:
                outside[key] += 1
                continue
            check(key not in result, "Repeated primary patient")
            published_name = row[fields.index("preferred_sample_name")]
            check(published_name in annotated, "No S5 column for matched primary")
            values = {CLINICAL: row[fields.index(CLINICAL)] or "Missing",
                      MUTATION: annotated[published_name] or "Blank", REVIEW: row[fields.index(REVIEW)]}
            result[key] = (cid, row[fields.index("parent_sample_ids")], values)
        check(result.keys() == roster, "Incomplete S1 matching")
        return result, sum(count > 1 for count in outside.values())
    finally:
        clinical.close()
        somatic.close()


def inventory(folder):
    manifest = (OUT / "trackA_a23_manifest.json").read_bytes()
    locked = json.loads((OUT / "trackA_a23_release/lock.json").read_text())
    check(sha256(manifest).hexdigest() == locked["assay_manifest_sha256"], "Manifest drift")
    roster = {(k, r["case_sha256"]) for k, g in json.loads(manifest)["cohorts"].items() for r in g["files"]}
    ann, outside_duplicates = load_annotations(folder, roster)
    counts, paired = {}, []
    for cohort, group in json.loads(manifest)["cohorts"].items():
        matches = Counter()
        records = []
        for row in group["files"]:
            case, parents, values = ann[(cohort, row["case_sha256"])]
            typ = link_parents(case, parents, row)
            matches[typ] += 1
            check(all(values[k] in options for k, options in SUBGROUPS.items()), "New annotation category")
            records.append(values)
        counts[cohort] = dict(
            primary_case_matches=len(records), specimen_linkage=dict(matches),
            fields={k: dict(Counter(r[k] for r in records)) for k in SUBGROUPS},
            idh1_cross_tab={v: dict(Counter(r[MUTATION] for r in records if r[CLINICAL] == v))
                            for v in SUBGROUPS[CLINICAL]})
        if cohort == "confirmatory":
            check(not matches["patient_only_parent_mismatch"], "Primary specimen mismatch")
            paired = records
    summary = dict(publication=SOURCE, files_sha256=SHEETS, manifest_sha256=locked["assay_manifest_sha256"],
                   cohorts=counts, fields=list(SUBGROUPS), repeated_primary_cases_outside_roster=outside_duplicates,
                   scope="Case-level annotations only. Discovery includes one parent mismatch and is inventory only.",
                   limits="R132H is one variant. A blank S5 cell does not establish wild type. No IDH2 or center "
                          "annotation was supplied in these primary cohort fields. No change to eligibility.")
    return summary, paired


def rate(k, total):
    return dict(numerator=k, denominator=total, fraction=(k/total if total else None),
                exact95=(interval(k, total) if total else None))


def summarize(cache, paired):
    check(verify(cache) == json.loads((OUT / "trackA_a23_readback.json").read_text()), "Readback drift")
    data = json.loads((OUT / "trackA_a23_confirmation/aggregate.json").read_text())
    with np.load(cache / "a23-once/probabilities.npz", allow_pickle=False) as scores:
        check(np.array_equal(scores["rna_ix"], np.arange(len(paired))), "Incomplete RNA order")
        flags = scores[data["primary"]] >= data["primary_threshold"]
    with np.load(cache / "a23-once/labels.npz", allow_pickle=False) as labels:
        ix, y = labels["ix"], labels["y"]
    check(np.array_equal(ix, np.unique(ix)) and np.isin(y, [0, 1]).all(), "Invalid eligibility")
    groups = {}
    for name, options in SUBGROUPS.items():
        table = {}
        for value in options:
            member = np.array([r[name] == value for r in paired])
            valid = member[ix]
            called = flags[ix][valid]
            truth = y[valid]
            n, positives, referrals = len(truth), int(sum(truth)), int(sum(called))
            hits = int(sum(truth[called]))
            size, early = int(member.sum()), int(flags[member].sum())
            table[value] = dict(
                matched=size, all_referred=early, mixed=size-n, mixed_referred=early-referrals,
                evaluable=n, losses=positives, hits=hits, missed=positives-hits, referrals=referrals,
                false_referrals=referrals-hits, recall=rate(hits, positives), workload=rate(referrals, n),
                specificity=rate(n-positives-referrals+hits, n-positives))
        for field, expected in {
            "matched": len(paired), "all_referred": data["all_rna_workload"]["referred"],
            "mixed": data["all_rna_workload"]["outside_endpoint"],
            "mixed_referred": data["all_rna_workload"]["outside_endpoint_referred"],
            "evaluable": data["n"], "losses": data["events"], "hits": data["primary_operating"]["true_positive"],
            "missed": data["primary_operating"]["missed"], "referrals": data["primary_operating"]["referrals"],
            "false_referrals": data["primary_operating"]["false_positive"]}.items():
            check(sum(d[field] for d in table.values()) == expected, "Strata do not partition original count")
        groups[name] = table
    return dict(scope="Descriptive post-test checks on the frozen primary decisions. No subgroup selection.",
                source=SOURCE, release=data["release"], score_digest=data["scores_sha256"],
                threshold=data["primary_threshold"], groups=groups,
                uncertainty="Two-sided 95% exact intervals. Undefined ratios are null. No subgroup hypothesis tests.",
                limits="Neither a negative R132H annotation nor a blank IDH1 cell establishes IDH-wildtype status. "
                       "Pathology review is an exploratory diagnostic. No exclusions or threshold changes.")


def main():
    args = argparse.ArgumentParser()
    args.add_argument("supplements", type=Path)
    args.add_argument("--saved-run", type=Path, help="Local cache of the previously completed test")
    options = args.parse_args()
    meta, rows = inventory(options.supplements)
    dest = OUT / "trackA_a23_annotations.json"
    if options.saved_run:
        check(meta == json.loads(dest.read_text()), "Annotation coverage drift")
        result = summarize(options.saved_run, rows)
        dest = OUT / "trackA_a23_annotation_groups.json"
    else:
        result = meta
    dest.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(json.loads(dest.read_text()) == result, "Incomplete annotation output")
    print(dest.name)


if __name__ == "__main__":
    main()
