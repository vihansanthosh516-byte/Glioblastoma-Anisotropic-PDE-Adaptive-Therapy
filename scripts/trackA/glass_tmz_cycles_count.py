"""Feasibility counts only (no models, no survival tests, no associations).

IDH-wildtype patients with primary + recurrence samples in cBioPortal
difg_glass (merged with difg_glass_2019 for patient-level attributes).

Reports:
 1. TREATMENT_TMZ_CYCLES (2019: TMZ_CYCLES) recorded; distribution; bins <=6, 7-11, >=12
 2. OS_MONTHS / OS_STATUS and POST_RECURRENCE_SURVIVAL_MONTHS (2019) availability
 3. MGMT_METHYLATION counts by value
 4. Cross-tab cycles bin x hypermutant (cell counts only)
"""
import json
import collections
import urllib.request

B = "https://www.cbioportal.org/api"
STUDIES = ["difg_glass", "difg_glass_2019"]
TMZ_CANDIDATES = ["TREATMENT_TMZ_CYCLES", "TMZ_CYCLES"]
OS_MONTHS, OS_STATUS = "OS_MONTHS", "OS_STATUS"
PRS = "POST_RECURRENCE_SURVIVAL_MONTHS"
MGMT = "MGMT_METHYLATION"
HYPER = "HYPERMUTATION_STATUS"
MC = "MUTATION_COUNT"
MC_THRESHOLD = 361
NA_VALUES = {"", "NA", "N/A", "NaN", "Unknown", "[Not Available]", "[Not Applicable]",
             "[Unknown]", "[Discrepancy]", "[Not Evaluated]"}


def get(path):
    req = urllib.request.Request(B + path, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=180) as r:
        return json.load(r)


def fetch_study(st):
    attr_ids = {a["clinicalAttributeId"] for a in get(f"/studies/{st}/clinical-attributes")}
    sample = get(f"/studies/{st}/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY&pageSize=100000")
    patient = get(f"/studies/{st}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=100000")
    return attr_ids, sample, patient


def valid(v):
    return v is not None and str(v).strip() not in NA_VALUES


def main():
    samples = collections.defaultdict(dict)   # sampleId -> attrs (merged across studies)
    sample_pat = {}                           # sampleId -> patientId
    pats = collections.defaultdict(dict)      # patientId -> patient attrs (merged)
    p2019 = {}                                # patientId -> 2019 patient attrs only
    conflicts = collections.Counter()
    present_attrs = {}

    for st in STUDIES:
        attr_ids, sample, patient = fetch_study(st)
        present_attrs[st] = sorted(attr_ids)
        for r in sample:
            sid, aid, val = r["sampleId"], r["clinicalAttributeId"], r["value"]
            sample_pat[sid] = r["patientId"]
            if aid in samples[sid] and samples[sid][aid] != val and valid(samples[sid][aid]):
                conflicts[aid] += 1
            if not valid(samples[sid].get(aid)):
                samples[sid][aid] = val
        for r in patient:
            pid, aid, val = r["patientId"], r["clinicalAttributeId"], r["value"]
            if st == "difg_glass_2019":
                p2019.setdefault(pid, {})[aid] = val
            if aid in pats[pid] and pats[pid][aid] != val and valid(pats[pid][aid]):
                conflicts["patient:" + aid] += 1
            if not valid(pats[pid].get(aid)):
                pats[pid][aid] = val

    print("Study attribute ids present (filtered to relevant):")
    keys = set(TMZ_CANDIDATES) | {OS_MONTHS, OS_STATUS, PRS, MGMT, HYPER, MC, "IDH_STATUS", "SAMPLE_TYPE"}
    for st in STUDIES:
        print(" ", st, sorted(k for k in present_attrs[st] if k in keys))
    print("Cross-study value conflicts (non-empty, differing):", dict(conflicts) or "none")

    by_pat = collections.defaultdict(list)
    for sid, pid in sample_pat.items():
        by_pat[pid].append(sid)

    def is_type(sid, token):
        return token in str(samples[sid].get("SAMPLE_TYPE") or "")

    def getv(pid, attr, sids):
        """First valid value: patient-level, then samples (primary before recurrence)."""
        if valid(pats[pid].get(attr)):
            return pats[pid][attr], "patient"
        for s in sids:
            if valid(samples[s].get(attr)):
                return samples[s][attr], "sample"
        return None, None

    # Sample-type and IDH value audit (all patients)
    print("SAMPLE_TYPE values:", dict(collections.Counter(
        str(v.get("SAMPLE_TYPE")) for v in samples.values())))
    idh_all = collections.Counter()
    for pid in by_pat:
        val, _ = getv(pid, "IDH_STATUS", by_pat[pid])
        idh_all[str(val)] += 1
    print("IDH_STATUS values (all patients with samples):", dict(idh_all))

    cohort = []
    for pid, sids in by_pat.items():
        prim = [s for s in sids if is_type(s, "rimary")]
        rec = [s for s in sids if is_type(s, "ecurren")]
        if not prim or not rec:
            continue
        idh, _ = getv(pid, "IDH_STATUS", sids)
        if not (idh and ("wt" in str(idh).lower() or "wildtype" in str(idh).lower())):
            continue
        cohort.append((pid, prim, rec))

    print(f"\nIDH-wildtype, primary + recurrence samples: N = {len(cohort)}")
    print(f"Patients in 2019 study patient table: {len(p2019)}; cohort patients found in 2019: "
          f"{sum(1 for pid, _, _ in cohort if pid in p2019)}")

    # 1. TMZ cycles
    tmz_name_used = collections.Counter()
    tmz_vals = collections.Counter()
    tmz_numeric = []
    tmz_nonnum = collections.Counter()
    tmz_missing = 0
    tmz_by_pid = {}
    for pid, prim, rec in cohort:
        val, lvl, name = None, None, None
        for cand in TMZ_CANDIDATES:
            v, l = getv(pid, cand, prim + rec)
            if v is not None:
                val, lvl, name = v, l, cand
                break
        if val is None:
            tmz_missing += 1
            continue
        tmz_name_used[f"{name} ({lvl})"] += 1
        tmz_vals[str(val)] += 1
        try:
            x = float(val)
            tmz_numeric.append(x)
            tmz_by_pid[pid] = x
        except (TypeError, ValueError):
            tmz_nonnum[str(val)] += 1

    def bin_of(x):
        if x <= 6:
            return "<=6"
        if x <= 11:
            return "7-11"
        return ">=12"

    print("\n1. TMZ cycles")
    print("  attribute used:", dict(tmz_name_used) or "none found")
    print("  recorded (non-NA):", len(tmz_numeric) + sum(tmz_nonnum.values()),
          "| missing/NA:", tmz_missing)
    print("  non-numeric values:", dict(tmz_nonnum) or "none")
    print("  value counts:", dict(sorted(tmz_vals.items(), key=lambda kv: kv[0])))
    bins = collections.Counter(bin_of(x) for x in tmz_numeric)
    print("  bins:", {b: bins.get(b, 0) for b in ["<=6", "7-11", ">=12"]})
    print("  negative/zero values:", sum(1 for x in tmz_numeric if x <= 0))

    # 2. Survival fields
    print("\n2. Survival fields (cohort N = %d)" % len(cohort))
    n_osm = sum(1 for pid, p, r in cohort if valid(getv(pid, OS_MONTHS, p + r)[0]))
    n_oss = sum(1 for pid, p, r in cohort if valid(getv(pid, OS_STATUS, p + r)[0]))
    n_both = sum(1 for pid, p, r in cohort
                 if valid(getv(pid, OS_MONTHS, p + r)[0]) and valid(getv(pid, OS_STATUS, p + r)[0]))
    n_prs = sum(1 for pid, p, r in cohort if valid(getv(pid, PRS, p + r)[0]))
    print(f"  OS_MONTHS non-NA: {n_osm}; OS_STATUS non-NA: {n_oss}; both: {n_both}")
    print(f"  POST_RECURRENCE_SURVIVAL_MONTHS non-NA: {n_prs}")
    st_vals = collections.Counter(str(getv(pid, OS_STATUS, p + r)[0]) for pid, p, r in cohort)
    print("  OS_STATUS values:", dict(st_vals))

    # 3. MGMT
    mg = collections.Counter(str(getv(pid, MGMT, p + r)[0]) for pid, p, r in cohort)
    print("\n3. MGMT_METHYLATION counts:", dict(mg))

    # 4. Cross-tab
    def rec_mc(rec):
        vals = []
        for s in rec:
            v = samples[s].get(MC)
            if valid(v):
                try:
                    vals.append(float(v))
                except (TypeError, ValueError):
                    pass
        return max(vals) if vals else None

    xt = collections.Counter()
    src = collections.Counter()
    disagree = 0
    for pid, prim, rec in cohort:
        h19 = p2019.get(pid, {}).get(HYPER)
        mc = rec_mc(rec)
        if valid(h19):
            hyp = str(h19).strip().lower() == "yes"
            src["2019 HYPERMUTATION_STATUS"] += 1
            if mc is not None and hyp != (mc >= MC_THRESHOLD):
                disagree += 1
        elif mc is not None:
            hyp = mc >= MC_THRESHOLD
            src["recurrence MUTATION_COUNT>=361 fallback"] += 1
        else:
            hyp = None
            src["unknown"] += 1
        x = tmz_by_pid.get(pid)
        col = "no TMZ value" if x is None else bin_of(x)
        hcol = {True: "hypermutant", False: "non-hypermutant", None: "hyper unknown"}[hyp]
        xt[(col, hcol)] += 1
    print("\n4. Cycles bin x hypermutant (cell counts)")
    print("  hypermutant source:", dict(src))
    print("  2019 flag vs recurrence MC>=361 disagreements (where both exist):", disagree)
    cols = ["<=6", "7-11", ">=12", "no TMZ value"]
    rows = ["hypermutant", "non-hypermutant", "hyper unknown"]
    for c in cols:
        print(f"  {c:>12}: " + ", ".join(f"{r}={xt.get((c, r), 0)}" for r in rows))


if __name__ == "__main__":
    main()
