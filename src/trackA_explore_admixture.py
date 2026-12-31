# Exploratory headroom check, SPENT TCGA-GBM only. Repeated CV inside TCGA; not evidence for any rule.
import sys,json
from pathlib import Path
W=Path(sys.argv[1]); C=Path(sys.argv[2]); sys.path.insert(0,str(W/"src"))
import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score,brier_score_loss
from trackA_a23_apply import read_rna
from trackA_a23_labels import decode
from trackA_tcga_transfer import rows
rs=rows(); F=C/"sealed-tcga"; g,x,_,_,_=read_rna(F,rs); L=np.log2(1+x); N=list(g.gene_name)
y=np.array([decode(F/r["dna"]["uuid"])[0]=="zero" for r in rs]).astype(int); old=np.array([r["rna"]["workflow_version"][:4]=="5d8c" for r in rs])
def m(s): 
    k=[N.index(q) for q in s.split() if q in N]; v=L[:,k]; return ((v-v.mean(0))/v.std(0)).mean(1)
v=lambda s:L[:,N.index(s)]
imm=m("PTPRC CD53 CD14 CD163 CSF1R ITGAM TYROBP FCER1G C1QA C1QB LST1 AIF1"); tc=m("CD3D CD3E CD2 CD247 LCK"); st=m("COL1A1 COL1A2 COL3A1 DCN LUM PDGFRB"); en=m("PECAM1 VWF CLDN5 CDH5"); ne=m("RBFOX3 SNAP25 SYT1 GABRA1"); ol=m("MBP PLP1 MOG MAG")
P=dict(immune=imm,tcell=tc,stroma=st,endoth=en,neuron=ne,oligo=ol)
print("Within TRUE LOSSES: does leftover CDKN2A/CDKN2B/MTAP RNA track normal-cell markers? (Spearman)")
for nm,k in (("old",old&(y==1)),("new",~old&(y==1))):
    for t in ("CDKN2A","CDKN2B","MTAP"): print(nm,t,{q:round(spearmanr(v(t)[k],P[q][k])[0],2) for q in P},"n",k.sum())
trio=np.c_[v("CDKN2A"),v("CDKN2B"),v("MTAP")]; adm=np.c_[tuple(P.values())]; a=v("CDKN2A")[:,None]; b=old.astype(float)[:,None]
S={"CDKN2A":a,"CDKN2A+normal cells":np.c_[a,adm],"trio":trio,"trio+immune":np.c_[trio,imm],"trio+normal cells":np.c_[trio,adm],"trio+batch":np.c_[trio,b],"trio+batch+normal cells":np.c_[trio,b,adm],"normal cells only":adm}
strat=y*2+old; out={k:[] for k in S}
for rep in range(40):
    p={k:np.zeros(len(y)) for k in S}
    for tr,te in StratifiedKFold(5,shuffle=True,random_state=rep).split(a,strat):
        for k,X in S.items(): p[k][te]=make_pipeline(StandardScaler(),LogisticRegression(C=1.,max_iter=2000)).fit(X[tr],y[tr]).predict_proba(X[te])[:,1]
    for k in S: out[k].append((roc_auc_score(y,p[k]),roc_auc_score(y[old],p[k][old]),roc_auc_score(y[~old],p[k][~old]),brier_score_loss(y,p[k])))
print("CV inside TCGA: AUC all/old/new, Brier")
for k in S: print(f"{k:26s}",np.round(np.mean(out[k],0),3))
for A,B in (("trio+normal cells","trio"),("trio+batch+normal cells","trio+batch"),("CDKN2A+normal cells","CDKN2A")):
    d=np.array(out[A])-np.array(out[B]); print("gain",A,"over",B,"AUC %.4f Brier %.4f; repeats with better Brier %d/40"%(d[:,0].mean(),d[:,3].mean(),(d[:,3]<0).sum()))
