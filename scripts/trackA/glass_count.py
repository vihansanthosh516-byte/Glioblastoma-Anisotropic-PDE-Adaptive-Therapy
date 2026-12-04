import json, urllib.request, collections, sys
B = "https://www.cbioportal.org/api"
def get(p): return json.load(urllib.request.urlopen(B + p))
for st in ["difg_glass", "difg_glass_2019"]:
    print("=====", st)
    for m in get(f"/studies/{st}/molecular-profiles"):
        print("profile", m["molecularProfileId"], m["molecularAlterationType"])
    for l in get(f"/studies/{st}/sample-lists"):
        print("list", l["sampleListId"], len(get(f"/sample-lists/{l['sampleListId']}/sample-ids")))
    attrs = get(f"/studies/{st}/clinical-attributes")
    print("attrs", [(a["clinicalAttributeId"], a["patientAttribute"]) for a in attrs])
    cd = get(f"/studies/{st}/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY&pageSize=100000")
    pd = get(f"/studies/{st}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=100000")
    json.dump({"sample": cd, "patient": pd}, open(sys.argv[1] + f"/{st}_clin.json", "w"))
