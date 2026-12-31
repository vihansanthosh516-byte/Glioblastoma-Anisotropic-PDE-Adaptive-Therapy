"""DEVELOPMENT analysis on TCGA non-GBM: do simple RNA rules for whole-gene CDKN2A loss fail at low tumour purity?
    python src/trackA_pancan_gap.py CACHE OUT.json
Gate-style numbers are descriptive. Purity = published ABSOLUTE (DNA-based), same 16-character sample only."""
import json,sys
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss,roc_auc_score
from sklearn.mixture import GaussianMixture
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from scipy.special import logit
from trackA_a23_apply import RELEASE,panel
from trackA_a23_elastic_folds import apply_elastic
C=Path(sys.argv[1]); OUT=Path(sys.argv[2])
genes=pd.read_csv(RELEASE/"genes.tsv",sep="\t",index_col=0); name=list(genes.gene_name)
order=[p for p in json.loads((C/"list.json").read_text()) if (C/(p+".npz")).exists()]
pol=json.loads((RELEASE/"policy.json").read_text())["cuts"]; prev=json.loads((RELEASE/"basefit.json").read_text())["prevalence"]
ab=pd.read_csv(C/"absolute.txt",sep="\t"); ab["s"]=ab["sample"].astype(str).str[:16]; ab=ab.dropna(subset=["purity"]).drop_duplicates("s").set_index("s").purity
MARK=dict(immune="PTPRC CD53 CD14 CD163 CSF1R ITGAM TYROBP FCER1G C1QA C1QB",tcell="CD3D CD3E CD2",stroma="COL1A1 COL1A2 COL3A1 DCN LUM PDGFRB",endoth="PECAM1 VWF CLDN5")
T=[];S={};lab=[];can=[];pur=[];flow={};M=[]
for p in order:
    z=np.load(C/(p+".npz")); d=z["dna"][:,0]; lo,mid,hi=d[:,1],d[:,0],d[:,2]     # file order: copy_number, min, max
    ok=np.isfinite(d).all(1)&np.isfinite(z["tpm"]).all(1); loss=ok&(hi==0)&(lo==0); keep=ok&(lo>=1); mix=ok&~loss&~keep; use=loss|keep
    L=np.log2(1+z["tpm"][use].astype(float)); s=panel(genes,L)
    with np.load(RELEASE/"elastic_fit.npz",allow_pickle=False) as f: s.update(apply_elastic(f,L))
    for k in ("single","trio","constrained","cnape","genome","locus_only"): S.setdefault(k,[]).append(s[k])
    T.append(L[:,[name.index(g) for g in("CDKN2A","CDKN2B","MTAP")]]); M.append(np.c_[tuple(L[:,[name.index(g) for g in q.split()]].mean(1) for q in MARK.values())])
    lab.append(loss[use]); can+= [p]*use.sum(); pur.append(ab.reindex(z["sample"][use]).to_numpy(float))
    flow[p]=dict(pairs=len(d),loss=int(loss.sum()),kept=int(keep.sum()),mixed_excluded=int(mix.sum()),unusable=int((~ok).sum()),with_purity=int(np.isfinite(pur[-1]).sum()),median_purity=float(np.nanmedian(pur[-1])))
T=np.vstack(T);M=np.vstack(M);y=np.concatenate(lab).astype(int);can=np.array(can);pur=np.concatenate(pur);S={k:np.concatenate(v) for k,v in S.items()}
lg={k:logit(np.clip(v,1e-9,1-1e-9)) for k,v in S.items()}
def zs(X): 
    o=X.copy()
    for p in order: k=can==p; o[k]=(X[k]-X[k].mean(0))/X[k].std(0)
    return o
def mix(s,equal=False,ref=0.):
    g=GaussianMixture(2,covariance_type="tied" if equal else "full",n_init=10,random_state=0).fit(s[:,None]); a=np.argsort(g.means_[:,0]); m=g.means_[a,0]; w=g.weights_[a]; v=np.array([g.covariances_.ravel()[0]]*2) if equal else g.covariances_.ravel()[a]
    if equal: return m.mean()
    if w.min()<max(3/len(s),.05) or (m[1]-m[0])/np.sqrt(v.mean())<1: return ref
    t=np.linspace(m[0],m[1],2001); f=lambda j:-.5*np.log(v[j])-(t-m[j])**2/(2*v[j]); c=np.where(np.diff(np.sign(f(1)-f(0))))[0]
    return t[c[0]] if len(c) else m.mean()
dec={}
for k in ("constrained","trio","cnape","genome"):
    dec[k+" fixed"]=S[k]>=pol[k]["guarded"]; a=np.zeros(len(y),bool); b=a.copy()
    for p in order:
        i=can==p; a[i]=lg[k][i]>=mix(lg[k][i]); b[i]=lg[k][i]>=mix(lg[k][i],True)
    dec[k+" MIX"]=a; dec[k+" BG14"]=b
# Retrained rivals: leave one cancer out on unlabelled-standardised genes; and cross-validation within cancer
Z=zs(T); Mz=zs(M); pz=np.where(np.isfinite(pur),pur,np.nan); have=np.isfinite(pz)
inter=lambda A,q:np.c_[A,q,A*q]
F={"trio":Z,"trio+normal-cell RNA":np.c_[Z,Mz],"trio x normal-cell RNA":np.c_[Z,Mz,Z*Mz[:,[0]],Z*Mz[:,[2]]],"trio x TRUE purity (oracle)":None}
pred={}
mdl=lambda:make_pipeline(StandardScaler(),LogisticRegression(C=1.,max_iter=5000))
q=np.zeros((len(y),1)); 
for p in order: i=(can==p)&have; q[i,0]=(pz[i]-np.nanmean(pz[have]))/np.nanstd(pz[have])
F["trio x TRUE purity (oracle)"]=inter(Z,q)
for k,X in F.items():
    o=np.full(len(y),np.nan)
    for p in order: te=(can==p)&have; tr=(can!=p)&have; o[te]=mdl().fit(X[tr],y[tr]).decision_function(X[te])
    pred["LOCO "+k]=o; reps=[]
    for r in range(5):
        o=np.full(len(y),np.nan)
        for p in order:
            i=np.flatnonzero((can==p)&have)
            for a,b in StratifiedKFold(5,shuffle=True,random_state=r).split(i,y[i]): o[i[b]]=mdl().fit(X[i[a]],y[i[a]]).decision_function(X[i[b]])
        reps.append(o)
    pred["within "+k]=np.mean(reps,0)
def wauc(s,m):  # concordance only between patients of the same cancer
    n=d=0
    for p in order:
        i=m&(can==p)&np.isfinite(s)
        if 0<y[i].sum()<i.sum(): w=y[i].sum()*(i.sum()-y[i].sum()); n+=w*roc_auc_score(y[i],s[i]); d+=w
    return round(n/d,3) if d else None
bins={"all":have,"purity <0.4":have&(pz<.4),"0.4-0.6":have&(pz>=.4)&(pz<.6),">=0.6":have&(pz>=.6)}
res=dict(note="Development data. TCGA non-GBM. Not a test.",flow=flow,bins={k:dict(n=int(m.sum()),loss=int(y[m].sum())) for k,m in bins.items()})
res["same_cancer_auc"]={k:{b:wauc(v,m) for b,m in bins.items()} for k,v in {**{f"frozen GBM {k}":lg[k] for k in lg},**pred}.items()}
def op(h,m): return dict(recall=round(float(h[m&(y==1)].mean()),3),sent=round(float(h[m].mean()),3),false_sent=round(float(h[m&(y==0)].mean()),3))
res["decisions_by_purity"]={k:{b:op(h,m) for b,m in bins.items()} for k,h in dec.items()}
res["decisions_by_cancer"]={k:{p:op(h,can==p) for p in order} for k,h in dec.items()}
# referral needed to catch 85% of losses, within cancer, for each ranking
def need(s,m,r=.85):
    out=[]
    for p in order:
        i=m&(can==p)&np.isfinite(s)
        if y[i].sum()>=10: t=np.sort(s[i][y[i]==1])[int(np.floor((1-r)*y[i].sum()))]; out.append((i.sum(),(s[i][y[i]==0]>=t).mean()))
    return round(float(np.average([b for _,b in out],weights=[a for a,_ in out])),3) if out else None
res["false_referral_needed_for_85pct_recall"]={k:{b:need(v,m) for b,m in bins.items()} for k,v in {**{f"frozen GBM {k}":lg[k] for k in lg},**pred}.items()}
rng=np.random.default_rng(0); g={}
for a in ("LOCO","within"):
    for k in list(F)[1:]:
        for b in ("all","purity <0.4"):
            m=bins[b]; base,new=pred[a+" trio"],pred[f"{a} {k}"]; ds=[]
            idx={(p,c):np.flatnonzero(m&(can==p)&(y==c)) for p in order for c in(0,1)}
            for _ in range(300):
                n1=n2=d=0
                for p in order:
                    u,v=idx[p,0],idx[p,1]
                    if len(u)<5 or len(v)<5: continue
                    u=rng.choice(u,len(u)); v=rng.choice(v,len(v)); j=np.r_[u,v]; w=len(u)*len(v); n1+=w*roc_auc_score(y[j],base[j]); n2+=w*roc_auc_score(y[j],new[j]); d+=w
                ds.append((n2-n1)/d)
            g[f"{a} {k} minus trio | {b}"]=[round(float(v),4) for v in (np.mean(ds),*np.percentile(ds,[2.5,97.5]))]
res["auc_gain_bootstrap95"]=g
OUT.parent.mkdir(parents=True,exist_ok=True); OUT.write_text(json.dumps(res,indent=1)+"\n")
for k,v in res.items():
    print("##",k); 
    if isinstance(v,dict): [print("  ",a,b) for a,b in v.items()]
    else: print("  ",v)
