import json, urllib.request, collections, sys
S = sys.argv[1]; B = "https://www.cbioportal.org/api"
def get(p): return json.load(urllib.request.urlopen(B + p))
def table(st):
    d = json.load(open(f"{S}/{st}_clin.json"))
    smp = collections.defaultdict(dict); pat = collections.defaultdict(dict)
    for r in d["sample"]: smp[r["sampleId"]][r["clinicalAttributeId"]] = r["value"]; smp[r["sampleId"]]["_p"] = r["patientId"]
    for r in d["patient"]: pat[r["patientId"]][r["clinicalAttributeId"]] = r["value"]
    return smp, pat
smp, pat = table("difg_glass")
rna = set(get("/sample-lists/difg_glass_rna_seq_mrna/sample-ids"))
seq = set(get("/sample-lists/difg_glass_sequenced/sample-ids"))
s19, p19 = table("difg_glass_2019")
hyp19 = {p: v.get("HYPERMUTATION_STATUS") for p, v in p19.items()}
print("2019 hypermut values:", collections.Counter(hyp19.values()))
print("sample types:", collections.Counter(v.get("SAMPLE_TYPE") for v in smp.values()))
print("IDH:", collections.Counter(v.get("IDH_STATUS") for v in smp.values()))
print("TMZ:", collections.Counter(v.get("TREATMENT_TMZ") for v in smp.values()))
by = collections.defaultdict(list)
for s, v in smp.items(): by[v["_p"]].append(s)
rows = []
for p, ss in by.items():
    prim = [s for s in ss if "rimary" in (smp[s].get("SAMPLE_TYPE") or "")]
    rec = [s for s in ss if "ecurren" in (smp[s].get("SAMPLE_TYPE") or "")]
    if not prim or not rec: continue
    idh = {smp[s].get("IDH_STATUS") for s in ss}
    if not any(i and i == "IDHwt" for i in idh): continue
    prim_rna = any(s in rna for s in prim)
    rec_seq = [s for s in rec if s in seq]
    tmz = any((smp[s].get("TREATMENT_TMZ") or "").lower() in ("yes", "true", "1") or (smp[s].get("ALKYLATING_AGENT_TX") or "").lower() in ("yes","true","1") for s in ss)
    mc = max([int(float(smp[s].get("MUTATION_COUNT") or 0)) for s in rec_seq] or [0])
    rows.append(dict(p=p, prim_rna=prim_rna, rec_seq=bool(rec_seq), tmz=tmz, rec_mc=mc, flag=hyp19.get(p)))
print("IDHwt patients with primary+recurrence:", len(rows))
el = [r for r in rows if r["prim_rna"] and r["rec_seq"]]
print("  + primary RNA + recurrence mutations:", len(el))
elt = [r for r in el if r["tmz"]]
print("  + TMZ recorded yes:", len(elt))
print("  2019 flag among eligible:", collections.Counter(r["flag"] for r in el))
mcs = sorted(r["rec_mc"] for r in el); print("  recurrence MUTATION_COUNT sorted:", mcs)
json.dump(rows, open(f"{S}/glass_pairs_rows.json", "w"), indent=1)
