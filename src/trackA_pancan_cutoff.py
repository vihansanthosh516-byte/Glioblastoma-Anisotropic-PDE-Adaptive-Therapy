"""DEVELOPMENT, TCGA non-GBM: can a label-free or leave-one-cancer-out cutoff hit a chosen recall? Three genes only.
    python src/trackA_pancan_cutoff.py CACHE OUT.json"""
import json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
from sklearn.linear_model import LogisticRegression
from sklearn.mixture import GaussianMixture
from trackA_a23_apply import RELEASE
C=Path(sys.argv[1]); names=list(pd.read_csv(RELEASE/"genes.tsv",sep="\t",index_col=0).gene_name); ix=[names.index(g) for g in("CDKN2A","CDKN2B","MTAP")]
D={}
for p in json.loads((C/"list.json").read_text()):
    z=np.load(C/(p+".npz")); d=z["dna"][:,0]; X=np.log2(1+z["tpm"][:,ix].astype(float)); hi,lo=d[:,2],d[:,1]; u=np.isfinite(d).all(1)&((hi==0)|(lo>=1)); D[p]=(X[u],(hi[u]==0).astype(int))
def two(s):
    g=GaussianMixture(2,n_init=10,random_state=0).fit(s[:,None]); j=int(np.argmax(g.means_)); return g.means_[j,0],np.sqrt(g.covariances_[j,0,0])
def report(f):
    r={p:(float(h[y==1].mean()),float(h.mean()),float(h[y==0].mean())) for p,(h,y) in f.items()}; H=np.concatenate([h for h,_ in f.values()]); Y=np.concatenate([y for _,y in f.values()])
    return dict(recall=round(float(H[Y==1].mean()),3),worst_cancer_recall=round(min(v[0] for v in r.values()),3),sent=round(float(H.mean()),3),false_sent=round(float(H[Y==0].mean()),3),cancers_at_85=sum(v[0]>=.85 for v in r.values()),by_cancer={p:[round(q,3) for q in v] for p,v in r.items()})
z=lambda X:(X-X.mean(0))/X.std(0); out={"note":"Development only. Target recall 0.90."}; F={}
for nm,fn in (("raw genes",lambda X:X),("per-cancer z-scores (no labels)",z)):
    a,b,o={}, {}, {}
    for p in D:
        tr=[q for q in D if q!=p]; X=np.vstack([fn(D[q][0]) for q in tr]); y=np.concatenate([D[q][1] for q in tr]); m=LogisticRegression(max_iter=5000).fit(X,y); s=m.decision_function(fn(D[p][0])); yy=D[p][1]
        # cutoff = mean over training cancers of each one's own 90%-recall cutoff
        t=np.mean([np.quantile(m.decision_function(fn(D[q][0]))[D[q][1]==1],.1) for q in tr]); a[p]=(s>=t,yy)
        mu,sd=two(s); b[p]=(s>=mu+norm.ppf(.1)*sd,yy); o[p]=(s>=np.quantile(s[yy==1],.1),yy)
    out[f"other cancers' cutoff | {nm}"]=report(a); out[f"mixture aimed at 90% | {nm}"]=report(b); out[f"ORACLE 90% cutoff (uses labels) | {nm}"]=report(o)
Path(sys.argv[2]).write_text(json.dumps(out,indent=1)+"\n")
for k,v in out.items(): print(k,"\n   ",{q:w for q,w in v.items()} if isinstance(v,dict) else v)
