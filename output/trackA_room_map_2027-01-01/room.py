import json,urllib.request,collections,os,sys
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
G="https://api.gdc.cancer.gov/"
def post(ep,b):
    r=urllib.request.Request(G+ep,data=json.dumps(b).encode(),headers={"Content-Type":"application/json"})
    return json.load(urllib.request.urlopen(r,timeout=300))["data"]["hits"]
man=json.load(open("/home/user/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/output/trackA_tcga_manifest.json"))
rows=man["cohorts"]["transfer"]["files"]
ids=[r["rna"]["uuid"] for r in rows]+[r["dna"]["uuid"] for r in rows]
hits=post("files",{"filters":{"op":"in","content":{"field":"file_id","value":ids}},"size":1000,"fields":"file_id,cases.submitter_id"})
case={h["file_id"]:h["cases"][0]["submitter_id"] for h in hits}
ROW=[(case[r["rna"]["uuid"]],r["rna"]["uuid"],r["dna"]["uuid"]) for r in rows]
def rd(u):
    p="/tmp/tcga/files/"+u
    if os.path.isdir(p): p=os.path.join(p,os.listdir(p)[0])
    return pd.read_csv(p,sep="\t",comment="#")
E={};C={}
for c,ru,du in ROW:
    t=rd(ru); t=t[t.gene_id.str.startswith("ENSG")]; E[c]=t.groupby("gene_name")["tpm_unstranded"].sum()
    d=rd(du); C[c]=d.set_index("gene_name")[["copy_number","min_copy_number","max_copy_number"]].groupby(level=0).first()
E=pd.DataFrame(E); cases=list(E.columns)
ploidy={c:np.nanmedian(C[c]["copy_number"]) for c in cases}
# mutations
genes=["TP53","PTEN","NF1","PIK3CA","PIK3R1","RB1","EGFR","ATRX","LZTR1","SPTA1","PDGFRA","IDH1","TERT","BRAF","STAG2","KEL"]
occ=post("ssm_occurrences",{"size":50000,"fields":"case.submitter_id,ssm.consequence.transcript.gene.symbol,ssm.consequence.transcript.consequence_type,ssm.consequence.transcript.is_canonical",
  "filters":{"op":"and","content":[{"op":"=","content":{"field":"case.project.project_id","value":"TCGA-GBM"}},{"op":"in","content":{"field":"ssm.consequence.transcript.gene.symbol","value":genes}}]}})
silent={"synonymous_variant","intron_variant","3_prime_UTR_variant","5_prime_UTR_variant","upstream_gene_variant","downstream_gene_variant","non_coding_transcript_exon_variant"}
mut=collections.defaultdict(set)
for o in occ:
    for t in o["ssm"].get("consequence") or []:
        tr=t["transcript"]
        if tr.get("is_canonical") and tr.get("consequence_type") not in silent:
            mut[tr["gene"]["symbol"]].add(o["case"]["submitter_id"])
le=np.log2(E+1)
out=[]
def rep(name,g,y,direction):
    y=np.array(y); n1=int(y.sum())
    if n1<8 or n1>len(y)-8 or g not in le.index: return
    a=roc_auc_score(y,direction*le.loc[g].values)
    out.append((name,g,n1,len(y)-n1,round(a,3)))
cnv=lambda c,g: C[c].loc[g] if g in C[c].index else None
for g in ["EGFR","PDGFRA","CDK4","MDM2","MDM4","MET","CDK6","MYCN","MYC"]:
    y=[int(cnv(c,g) is not None and cnv(c,g)["copy_number"]>=max(5,2*ploidy[c])) for c in cases]; rep("amp",g,y,1)
for g in ["CDKN2A","PTEN","RB1","NF1","QKI","CDKN2C"]:
    y=[int(cnv(c,g) is not None and cnv(c,g)["max_copy_number"]==0) for c in cases]; rep("homdel",g,y,-1)
for g in genes:
    y=[int(c in mut[g]) for c in cases]; rep("mut",g,y,-1)
for g in ["PTEN","NF1","RB1","TP53"]:
    y=[int(c in mut[g] or (cnv(c,g) is not None and cnv(c,g)["max_copy_number"]==0)) for c in cases]; rep("mut_or_homdel",g,y,-1)
# arm-level: chr7 gain / chr10 loss by median CN of genes on those chromosomes -> need chrom column
d0=rd(ROW[0][2]); chrom=d0.groupby("gene_name")["chromosome"].first()
for ch,name,dirn in [("chr7","chr7_gain",1),("chr10","chr10_loss",-1)]:
    gl=[g for g in chrom.index if chrom[g]==ch and g in le.index]
    y=[]
    for c in cases:
        v=np.nanmedian(C[c].reindex(gl)["copy_number"]); y.append(int(v>ploidy[c]) if dirn==1 else int(v<ploidy[c]))
    y=np.array(y)
    if 8<=y.sum()<=len(y)-8:
        a=roc_auc_score(y,dirn*le.loc[gl].mean().values); out.append((name,"arm mean",int(y.sum()),len(y)-int(y.sum()),round(a,3)))
df=pd.DataFrame(out,columns=["kind","gene","pos","neg","auc_cognate_rna"]).sort_values("auc_cognate_rna")
print(df.to_string(index=False)); df.to_csv("room.csv",index=False)
