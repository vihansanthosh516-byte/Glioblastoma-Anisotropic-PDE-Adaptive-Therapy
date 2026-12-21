"""Gate step 1 (paper/integration_real_test_rules_2026-12-21.md): GISTIC CDKN2A calls against WGS in TCGA-LGG.

LABELS ONLY. This script requests one gene (CDKN2A, Entrez 1029) from one copy-number profile. It never requests
clinical or survival data. Reference rules are imported unchanged from integration_wgs_cdkn2a.py (fixed in ad22e5e).
cBioPortal IDs stop at the sample type (TCGA-xx-xxxx-01). The vial is checked with the ABSOLUTE table, which names the
array vial: a sample enters the primary set only if that vial equals the WGS vial.
Writes data/external/cbioportal_lgg/gistic_cdkn2a.json (not in git) and output/integration_lgg_labels_2026-12-21.json.
"""
import csv
import json
import statistics
import urllib.request

import integration_wgs_cdkn2a as W

STUDY = "lgg_tcga_pan_can_atlas_2018"
URL = f"https://www.cbioportal.org/api/molecular-profiles/{STUDY}_gistic/molecular-data/fetch"
RAW = W.ROOT / "data" / "external" / "cbioportal_lgg" / "gistic_cdkn2a.json"
OUT = W.ROOT / "output" / "integration_lgg_labels_2026-12-21.json"


def fetch():
    if not RAW.exists():
        req = urllib.request.Request(URL, json.dumps({"entrezGeneIds": [1029], "sampleListId": f"{STUDY}_cna"}).encode(),
                                     {"Content-Type": "application/json", "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=120) as r:
            d = json.loads(r.read())
        RAW.parent.mkdir(parents=True, exist_ok=True)
        RAW.write_text(json.dumps([{"sampleId": x["sampleId"], "value": x["value"]} for x in d], indent=0))
    d = json.loads(RAW.read_text())
    v = {x["sampleId"]: int(x["value"]) for x in d}
    assert len(v) == len(d) and set(v.values()) <= {-2, -1, 0, 1, 2}
    return v


if __name__ == "__main__":
    gis = fetch()
    pur = {}
    with W.PUR.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                pur[r["sample"][:16]] = (float(r["purity"]), float(r["ploidy"]))
            except ValueError:
                pass
    rows, seen = [], set()
    for m in sorted(json.loads((W.SEG / "manifest.json").read_text())["files"], key=lambda x: x["sample"]):
        if m["project"] != "TCGA-LGG" or m["pid"] in seen:
            continue
        seen.add(m["pid"])
        lg = W.signal(W.SEG / "seg" / f"{m['id']}.seg.txt")[0]
        p, q = pur.get(m["sample"], (None, None))
        c = (2 ** lg * (p * q + 2 * (1 - p)) - 2 * (1 - p)) / p if lg is not None and p else None
        rows.append({"log2": lg, "p": p, "c": c, "g": gis.get(m["sample"][:15])})
    use = [r for r in rows if r["c"] is not None and r["g"] is not None]
    raw = [r for r in rows if r["log2"] is not None and r["g"] is not None]
    refs = {"PRIMARY_c<0.5": (use, lambda r: r["c"] < 0.5), "c<0.3": (use, lambda r: r["c"] < 0.3),
            "c<0.7": (use, lambda r: r["c"] < 0.7), "raw_log2<-1": (raw, lambda r: r["log2"] < -1.0),
            "c<0.5_purity>=0.5": ([r for r in use if r["p"] >= 0.5], lambda r: r["c"] < 0.5)}
    res = {k: W.table([(f(r), r["g"] == -2) for r in s]) for k, (s, f) in refs.items()}
    for t in res.values():
        t["PPV"] = round(t["TP"] / (t["TP"] + t["FP"]), 3) if t["TP"] + t["FP"] else None
    grp = {"TP": (True, True), "FN": (True, False), "FP": (False, True), "TN": (False, False)}
    med = {k: [round(statistics.median(v), 2) if v else None for v in
               ([r["p"] for r in use if (r["c"] < 0.5, r["g"] == -2) == g], [r["c"] for r in use if (r["c"] < 0.5, r["g"] == -2) == g])]
           for k, g in grp.items()}
    out = {"labels_only": True, "source": URL, "n_gistic": len(gis), "n_wgs_patients": len(rows), "n_primary": len(use),
           "gistic_value_counts": {str(v): sum(x == v for x in gis.values()) for v in range(-2, 3)},
           "median_purity_and_c_by_group": med,
           "false_calls_gistic_minus2_c": sorted(round(r["c"], 2) for r in use if r["g"] == -2 and r["c"] >= 0.5),
           "missed_c_and_gistic": sorted((round(r["c"], 2), r["g"]) for r in use if r["g"] != -2 and r["c"] < 0.5), "results": res}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "results"}, indent=0))
    for k, t in res.items():
        print(k, t)
