"""Exploratory, SPENT TCGA-GBM only. Are there enough other whole-gene losses to act as RNA anchors, and do they set a usable batch cutoff?"""
import sys,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
W=Path(sys.argv[1]); C=Path(sys.argv[2]); sys.path.insert(0,str(W/"src"))
import numpy as np,pandas as pd
from sklearn.metrics import roc_auc_score
from trackA_a23_apply import read_rna
from trackA_tcga_transfer import rows
rs=rows(); F=C/"sealed-tcga"; g,x,_,_,_=read_rna(F,rs); L=np.log2(1+x); old=np.array([r["rna"]["workflow_version"][:4]=="5d8c" for r in rs])
def dna(r):
    d=pd.read_csv(F/r["dna"]["uuid"],sep="\t"); d.index=d.gene_id.str.split(".").str[0]; d=d[~d.index.duplicated(keep=False)]
    return d[["min_copy_number","max_copy_number"]].reindex(g.index).to_numpy(float)
with ThreadPoolExecutor(8) as p: D=np.stack(list(p.map(dna,rs)))
pos=pd.read_csv(F/rs[0]["dna"]["uuid"],sep="\t"); pos.index=pos.gene_id.str.split(".").str[0]; pos=pos[~pos.index.duplicated()].reindex(g.index)
zero=D[...,1]==0; keep=D[...,0]>=1; cod=(g.gene_type=="protein_coding").to_numpy()
near=((pos.chromosome=="chr9")&(pos.start.between(19e6,26e6))).to_numpy(); n9=np.where(near)[0]
c=zero.sum(0); far=cod&~near
print("coding genes with whole-gene loss in >=1/3/5/10 patients, outside 9p21:",[int((far&(c>=k)).sum()) for k in(1,3,5,10)])
print("patients with >=1 such gene outside 9p21: old",(zero[old][:,far].any(1)).sum(),"/",old.sum(),"new",(zero[~old][:,far].any(1)).sum(),"/",(~old).sum())
o=np.argsort(-c*far)[:20]; print("top outside 9p21",[(g.gene_name.iloc[i],pos.chromosome.iloc[i],int(c[i])) for i in o])
expr=np.array([np.median(L[keep[:,i],i]) if keep[:,i].sum()>20 else 0 for i in range(len(g))])
print("9p21 coding neighbours expressed (median log2 TPM>1 when kept):",[(g.gene_name.iloc[i],int(c[i]),round(expr[i],1)) for i in n9 if cod[i] and expr[i]>1])
print("Residual RNA of deleted genes, as share of that gene's kept median (log2 drop), by batch")
for nm,m in (("outside 9p21",far),("9p21 neighbours",cod&near&~g.gene_name.isin(["CDKN2A"]).to_numpy()),("CDKN2A",(g.gene_name=="CDKN2A").to_numpy())):
    for b,k in (("old",old),("new",~old)):
        v=[]
        for i in np.where(m&(expr>2))[0]:
            base=np.median(L[k&keep[:,i],i]) if (k&keep[:,i]).sum()>10 else np.nan
            v+=list(L[k&zero[:,i],i]-base)
        v=np.array(v)[np.isfinite(v)]; print(f"  {nm:16s} {b}: n events {len(v)}",("quartiles "+str(np.round(np.percentile(v,[10,25,50,75,90]),2))) if len(v) else "")
