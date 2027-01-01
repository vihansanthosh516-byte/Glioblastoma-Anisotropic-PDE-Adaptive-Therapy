exec(open("room.py").read().split("le=np.log2(E+1)")[0])
le=np.log2(E+1)
d0=rd(ROW[0][2]).groupby("gene_name").first()
ch=d0[d0.chromosome=="chr10"].sort_values("start")
ch=ch[[g in le.index and le.loc[g].mean()>2 for g in ch.index]]
i=list(ch.index).index("PTEN")
nb=[g for g in ch.index[max(0,i-15):i+16] if g!="PTEN"]
ytr=np.array([int(c in mut["PTEN"] or (C[c].loc["PTEN"]["max_copy_number"]==0)) for c in cases])
ym=np.array([int(c in mut["PTEN"]) for c in cases]); yd=np.array([int(C[c].loc["PTEN"]["max_copy_number"]==0) for c in cases])
s_raw=-le.loc["PTEN"].values
s_nb=-(le.loc["PTEN"]-le.loc[nb].mean()).values
s_chr=-(le.loc["PTEN"]-le.loc[list(ch.index)].mean()).values
for nm,y in [("mut_or_del",ytr),("mut",ym),("homdel",yd)]:
    print(nm,int(y.sum()),"raw",round(roc_auc_score(y,s_raw),3),"nb30",round(roc_auc_score(y,s_nb),3),"chr10",round(roc_auc_score(y,s_chr),3))
# mutation type breakdown
occ2=post("ssm_occurrences",{"size":5000,"fields":"case.submitter_id,ssm.consequence.transcript.consequence_type,ssm.consequence.transcript.is_canonical,ssm.consequence.transcript.gene.symbol",
 "filters":{"op":"and","content":[{"op":"=","content":{"field":"case.project.project_id","value":"TCGA-GBM"}},{"op":"=","content":{"field":"ssm.consequence.transcript.gene.symbol","value":"PTEN"}}]}})
ty={}
for o in occ2:
    for t in o["ssm"]["consequence"]:
        if t["transcript"].get("is_canonical") and t["transcript"]["gene"]["symbol"]=="PTEN": ty.setdefault(o["case"]["submitter_id"],set()).add(t["transcript"]["consequence_type"])
trunc={c for c,v in ty.items() if v&{"stop_gained","frameshift_variant","splice_acceptor_variant","splice_donor_variant"}}
yt=np.array([int(c in trunc) for c in cases]); print("truncating",int(yt.sum()),"raw",round(roc_auc_score(yt,s_raw),3),"nb30",round(roc_auc_score(yt,s_nb),3))
ymis=np.array([int(c in mut["PTEN"] and c not in trunc) for c in cases]); print("missense_etc",int(ymis.sum()),"raw",round(roc_auc_score(ymis,s_raw),3))
