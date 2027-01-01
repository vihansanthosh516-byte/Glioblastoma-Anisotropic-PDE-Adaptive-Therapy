"""Sums up the second scan. Writes two files: output/rowfix_scan2_2026-12-31.json (numbers only, no series numbers) and data/external/rowfix_scan2/LEADS_LOCAL.tsv (with series, labs and contacts; never in git).
python3 src/rowfix_scan2_count.py"""
import json
import re
import urllib.error

import rowfix_scan2 as Q

import numpy as np

KNOWN = Q.D / "known.txt"  # the finds of the first scan, one series per line (local)
OUT = Q.S.ROOT / "output/rowfix_scan2_2026-12-31.json"


def rows(f):
    return [json.loads(l) for l in (Q.D / f).read_text().splitlines()]


def head(g, p):
    """title, contact, mail, paper and samples of a series (kept local)"""
    f = Q.D / "heads" / f"{g}.json"
    if not f.exists():
        h = {}
        for n in (f"{g}_series_matrix", f"{g}-{p}_series_matrix"):
            try:
                for l in Q.lines(f"{Q.BASE}/series/{g[:-3]}nnn/{g}/matrix/{n}.txt.gz", 1e6):
                    l = l.decode("utf8", "replace")
                    if l.startswith("!series_matrix_table_begin"):
                        break
                    k, _, v = l.partition("\t")
                    h.setdefault(k[1:], []).append(v.strip().strip('"') if k.startswith("!Series") else re.findall(r"GSM\d+", v) if k == "!Sample_geo_accession" else v[:300])
                break
            except urllib.error.HTTPError:
                continue
        f.parent.mkdir(exist_ok=True)
        f.write_text(json.dumps(h))
    return json.loads(f.read_text())


def main():
    R1, R2 = rows("step1.jsonl"), rows("step2.jsonl")
    lim, known = Q.limits(R1), set(KNOWN.read_text().split())
    read = [r for r in R1 if r["state"] == "read"]
    can = [r for r in read if any(Q.checkable(q) for q in r["look"])]
    out = dict(entries=len(R1), read=len(read), checkable=len(can), flagged=sum(Q.flagged(r, lim) for r in R1), step2=len(R2),
               each_chip={p: dict(entries=sum(r["chip"] == p for r in R1), checkable=sum(r["chip"] == p for r in can)) for p in Q.CHIPS})
    L = []
    for r in R2:
        k = [q["kind"] for q in r["look"]]
        sus, low = k.count("suspect") >= min(2, max(len(k), 1)), bool(k) and all(q.get("fit", 9) < .2 for q in r["look"])
        if not (sus or low):
            continue
        h = head(r["series"], r["chip"])
        f = Q.D / "check" / f"{r['series']}.json"
        c = json.loads(f.read_text()) if f.exists() else {}
        raw = [(n, v) for n, v in c.items() if isinstance(v, dict)]
        best = lambda v, what: max(v.get(what, {}).get("best_match_per_sample", [np.nan]))
        state = "no raw table to compare"
        for n, v in raw:
            new, old, all_old = best(v, "rowfix names, changed rows only"), best(v, "published names, changed rows only"), best(v, "published names")
            if c["changed"] > .02 and new >= .9 and old < .5:
                state = "confirmed, repaired"
                break
            if c["changed"] > .02 and old > .9:
                state = "raw table has the same names as the published one"
            elif (all_old < .5 or old < .5) and v["raw_fits_usual_levels"] > .6:
                state = "names do not fit the raw table, not repaired" if c["changed"] <= .02 or not new >= .7 else f"raw table fits the rowfix names better ({new:.2f} against {old:.2f}), limit missed"
        L.append(dict(series=r["series"], chip=r["chip"], lead="suspect" if sus else "no fit", state=state, known=r["series"] in known, named=c.get("named"), changed=c.get("changed"),
                      shifts=[(s["order"], s["shift"], s["windows"], round(s["fit_there"], 2)) for s in r["look"][0].get("shifts", [])[:2]],
                      samples=set(h.get("Sample_geo_accession", [[]])[0]), contact=h.get("Series_contact_name", [""])[0], mail=h.get("Series_contact_email", [""])[0], place=h.get("Series_contact_institute", [""])[0],
                      title=h.get("Series_title", [""])[0], paper=" ".join(h.get("Series_pubmed_id", [])), date=h.get("Series_submission_date", [""])[0]))
    order = ["confirmed, repaired", "raw table has", "raw table fits", "names do not fit", "no raw"]
    L.sort(key=lambda q: (not q["known"], q["lead"] != "suspect", next(i for i, o in enumerate(order) if q["state"].startswith(o)), len(q["samples"])))
    kept = []
    for q in L:  # a series whose samples are also in another lead (super series) counts once
        q["same_samples_as"] = next((k["series"] for k in kept if k["samples"] & q["samples"]), "")
        if not q["same_samples_as"]:
            kept.append(q)
    with open(Q.D / "LEADS_LOCAL.tsv", "w") as h:
        col = ["series", "chip", "lead", "state", "known", "same_samples_as", "named", "changed", "shifts", "contact", "mail", "place", "paper", "date", "title"]
        h.write("\t".join(col) + "\n" + "".join("\t".join(str(q[c]) for c in col) + "\n" for q in L))
    new = [q for q in kept if not q["known"]]
    n = {}
    for q in new:
        n.setdefault(q["lead"], {}).setdefault(re.sub(r" \(.*\)", "", q["state"]), []).append(q)
    out["leads_without_doubles"] = {a: {b: dict(series=len(v), labs=len({q["contact"] for q in v}), with_paper=sum(bool(q["paper"]) for q in v)) for b, v in d.items()} for a, d in n.items()}
    out["confirmed_share_of_rows_named"] = sorted(round(q["named"], 3) for q in new if q["state"] == "confirmed, repaired")
    out["confirmed_share_of_rows_changed"] = sorted(round(q["changed"], 3) for q in new if q["state"] == "confirmed, repaired")
    out["no_raw_table_but_over_90_percent_of_rows_get_another_name"] = sum(q["lead"] == "suspect" and q["state"].startswith("no raw") and (q["changed"] or 0) > .9 for q in new)
    out["found_again_from_first_scan"] = sum(q["known"] for q in L)
    out["left_out_as_double"] = len(L) - len(kept)
    D = [json.loads(f.read_text()) for q in new if q["state"] == "confirmed, repaired" for f in [Q.D / "real" / f"{q['series']}.json"] if f.exists()]
    D = [d for d in D if d.get("scored", 0) >= .2 * d["rows"]]  # fewer scored rows say nothing about the table
    if D:
        out["rivals_on_confirmed"] = dict(tables=len(D), rows_scored=sum(d["scored"] for d in D), right_wrong={m: dict(mean=[float(v) for v in np.mean([d[m] for d in D if m in d], 0)], tables=sum(m in d for d in D), lowest_right=min(d[m][0] for d in D if m in d), highest_wrong=max(d[m][1] for d in D if m in d))
                                          for m in ("rowfix, several labs", "rowfix, one lab", "window by window", "one shift", "MuFu (our copy)", "published names")})
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
