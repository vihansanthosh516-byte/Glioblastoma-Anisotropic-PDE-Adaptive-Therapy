import json, sys, collections
rows = json.load(open(sys.argv[1]))
el = [r for r in rows if r["prim_rna"] and r["rec_seq"]]
for r in sorted(el, key=lambda r: -r["rec_mc"])[:16]:
    print(r["p"], r["rec_mc"], "flag=", r["flag"], "tmz=", r["tmz"])
print(collections.Counter((r["rec_mc"] >= 361, r["flag"]) for r in el))
print([ (r["p"],r["rec_mc"]) for r in el if r["flag"]=="Yes" and r["rec_mc"]<361])
