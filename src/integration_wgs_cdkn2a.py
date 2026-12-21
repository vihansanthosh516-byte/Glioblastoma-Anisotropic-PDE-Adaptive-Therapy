"""Array CDKN2A calls against WGS in the same TCGA-GBM tumour sample (measures Se/Sp; bug doc I-3).

RULES FIXED BEFORE ANY COMPARISON WITH ARRAY CALLS (2026-12-21):
- WGS signal: length-weighted mean log2 copy ratio (GATK4 CNV segments) over the CDKN2A gene body, GRCh38
  chr9:21967752-21995301.
- Primary reference: tumour copy number c from purity p and ploidy q (ABSOLUTE table):
  c = (2^log2 * (p*q + 2*(1-p)) - 2*(1-p)) / p. Homozygous deletion (HD) if c < 0.5.
- Primary set: WGS and array from the same sample vial (16-character barcode), purity known.
- Sensitivity references: c < 0.3, c < 0.7, raw log2 < -1.0 (needs no purity), and the primary rule at purity >= 0.5.
- Array call HD: ASCAT3, ASCAT2, ABSOLUTE copy number 0; GISTIC -2.
- Se = P(array HD | WGS HD), Sp = P(array not HD | WGS not HD), Wilson 95% intervals.
Limits: WGS is a second method, not FISH. Purity and ploidy come from arrays, so the primary reference is not fully
independent; the raw log2 rule is. No survival data are read.
Writes output/integration_wgs_cdkn2a_2026-12-21.json and a per-sample CSV.
"""
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SEG = ROOT / "data" / "external" / "gdc_wgs_cnv"
ARR = ROOT / "data" / "trackC_cdkn2a"
PUR = ROOT / "data" / "external" / "trackA_tcga_purity" / "absolute.txt"
OUT = ROOT / "output" / "integration_wgs_cdkn2a_2026-12-21.json"
G0, G1 = 21967752, 21995301


def signal(path):
    num = den = 0.0
    nseg = 0
    with path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["Chromosome"] in ("chr9", "9"):
                w = min(int(r["End"]), G1) - max(int(r["Start"]), G0)
                if w > 0:
                    num, den, nseg = num + w * float(r["Segment_Mean"]), den + w, nseg + 1
    return (num / den if den else None), den / (G1 - G0), nseg


def wilson(k, n, z=1.959964):
    if not n:
        return [None, None]
    p, d = k / n, 1 + z * z / n
    m, h = (p + z * z / (2 * n)) / d, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(m - h, 3), round(m + h, 3)]


def table(pairs):
    tp = sum(1 for r, a in pairs if r and a)
    fn = sum(1 for r, a in pairs if r and not a)
    fp = sum(1 for r, a in pairs if not r and a)
    tn = sum(1 for r, a in pairs if not r and not a)
    rate = lambda k, n: round(k / n, 3) if n else None
    return {"n": len(pairs), "TP": tp, "FN": fn, "FP": fp, "TN": tn,
            "Se": rate(tp, tp + fn), "Se_CI": wilson(tp, tp + fn), "Sp": rate(tn, tn + fp), "Sp_CI": wilson(tn, tn + fp)}


def arrays():
    calls = {}
    for k in ("ascat3", "ascat2", "absolute"):
        d = {}
        with (ARR / f"cn_gene_level_{k}.csv").open() as f:
            for r in csv.DictReader(f):
                if r["gene_name"] == "CDKN2A" and r["copy_number"] not in ("", "NA"):
                    d.setdefault(r["sample_barcode"][:16], set()).add(float(r["copy_number"]) == 0)
        calls[k] = d
    with (ARR / "gistic_cdkn2a.csv").open() as f:
        d = {}
        for r in csv.DictReader(f):
            if r["value"] not in ("", "NA"):
                d.setdefault(r["sample_barcode"][:16], set()).add(float(r["value"]) == -2)
        calls["gistic"] = d
    # a sample with two conflicting files for one caller is dropped for that caller
    return ({k: {s: next(iter(v)) for s, v in d.items() if len(v) == 1} for k, d in calls.items()},
            {k: sum(len(v) > 1 for v in d.values()) for k, d in calls.items()})


if __name__ == "__main__":
    pur = {}
    with PUR.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                pur[r["sample"][:16]] = (float(r["purity"]), float(r["ploidy"]))
            except ValueError:
                pass
    man = json.loads((SEG / "manifest.json").read_text())
    calls, conflict = arrays()
    rows = []
    for m in man["files"]:
        if m["project"] != "TCGA-GBM":
            continue  # array calls on disk are GBM only
        lg, cover, nseg = signal(SEG / "seg" / f"{m['id']}.seg.txt")
        p, q = pur.get(m["sample"], (None, None))
        c = (2 ** lg * (p * q + 2 * (1 - p)) - 2 * (1 - p)) / p if lg is not None and p else None
        rows.append({"pid": m["pid"], "sample": m["sample"], "log2": lg, "gene_covered": round(cover, 3), "n_seg": nseg,
                     "purity": p, "ploidy": q, "c": c, **{k: calls[k].get(m["sample"]) for k in calls}})
    refs = {"PRIMARY_c<0.5": lambda r: None if r["c"] is None else r["c"] < 0.5,
            "c<0.3": lambda r: None if r["c"] is None else r["c"] < 0.3,
            "c<0.7": lambda r: None if r["c"] is None else r["c"] < 0.7,
            "raw_log2<-1": lambda r: None if r["log2"] is None else r["log2"] < -1.0,
            "c<0.5_purity>=0.5": lambda r: None if r["c"] is None or r["purity"] < 0.5 else r["c"] < 0.5}
    res = {n: {k: table([(f(r), r[k]) for r in rows if f(r) is not None and r[k] is not None]) for k in calls}
           for n, f in refs.items()}
    cs = [r["c"] for r in rows if r["c"] is not None]
    edges = [-9, 0, .1, .2, .3, .4, .5, .6, .7, .8, 1, 1.5, 2.5, 99]
    out = {"n_wgs_gbm": len(rows), "n_signal": sum(r["log2"] is not None for r in rows), "n_purity": len(cs),
           "same_vial_array": {k: sum(r[k] is not None for r in rows) for k in calls},
           "conflicting_samples_dropped": conflict, "hist_edges": edges,
           "hist_c": [sum(a <= c < b for c in cs) for a, b in zip(edges, edges[1:])], "results": res}
    OUT.write_text(json.dumps(out, indent=1))
    with OUT.with_suffix(".csv").open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps({k: v for k, v in out.items() if k != "results"}))
    for n in res:
        for k, t in res[n].items():
            print(f"{n:18s} {k:9s} n {t['n']:3d} TP {t['TP']} FN {t['FN']} FP {t['FP']} TN {t['TN']}  Se {t['Se']} {t['Se_CI']}  Sp {t['Sp']} {t['Sp_CI']}")
