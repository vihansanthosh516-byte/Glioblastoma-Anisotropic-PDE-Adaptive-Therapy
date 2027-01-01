exec(open("room.py").read().split("le=np.log2(E+1)")[0])
le=np.log2(E+1)
flt={"op":"and","content":[{"op":"=","content":{"field":"cases.project.project_id","value":"TCGA-GBM"}},{"op":"=","content":{"field":"data_type","value":"Protein Expression Quantification"}}]}
h=post("files",{"filters":flt,"size":2000,"fields":"file_id,access,cases.submitter_id,cases.samples.sample_type"})
print("RPPA files",len(h), collections.Counter(x["access"] for x in h))
byc={x["cases"][0]["submitter_id"]:x["file_id"] for x in h if x["access"]=="open"}
common=[c for c in cases if c in byc]; print("overlap with 172",len(common))
vals={}
for c in common:
    import time
    for k in range(6):
        try:
            t=pd.read_csv(urllib.request.urlopen(G+"data/"+byc[c],timeout=120),sep="\t"); break
        except Exception: time.sleep(2**k)
    vals[c]=t.set_index("peptide_target")["protein_expression"]
P=pd.DataFrame(vals)
print([x for x in P.index if "PTEN" in x or "AKT" in x or "S6" in x][:20])
y=np.array([int(c in mut["PTEN"] or C[c].loc["PTEN"]["max_copy_number"]==0) for c in common])
ym=np.array([int(c in mut["PTEN"]) for c in common])
for t in [x for x in P.index if x.startswith("PTEN") or x.startswith("AKT_p") or x.startswith("S6_p")]:
    v=P.loc[t].astype(float).values; ok=~np.isnan(v)
    print(t, "mut_or_del",y[ok].sum(),round(roc_auc_score(y[ok],-v[ok]),3),"mut",ym[ok].sum(),round(roc_auc_score(ym[ok],-v[ok]),3))
print("RNA on same patients", round(roc_auc_score(y,-le.loc["PTEN",common].values),3))
