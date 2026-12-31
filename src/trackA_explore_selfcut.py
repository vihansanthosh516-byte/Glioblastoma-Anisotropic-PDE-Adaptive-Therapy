# Exploratory, SPENT TCGA-GBM. Frozen CPTAC-trained scores; per-batch cutoff set WITHOUT labels. Labels used only to grade.
import sys,json
from pathlib import Path
W=Path(sys.argv[1]); C=Path(sys.argv[2]); sys.path.insert(0,str(W/"src"))
import numpy as np
from scipy.special import logit
from sklearn.mixture import GaussianMixture
from sklearn.metrics import roc_auc_score
from trackA_a23_labels import decode
from trackA_tcga_transfer import rows
from trackA_a23_apply import RELEASE
rs=rows(); y=np.array([decode(C/"sealed-tcga"/r["dna"]["uuid"])[0]=="zero" for r in rs]); old=np.array([r["rna"]["workflow_version"][:4]=="5d8c" for r in rs])
z=np.load(C/"tcga-once/probabilities.npz"); pol=json.loads((RELEASE/"policy.json").read_text()); prev=json.loads((RELEASE/"basefit.json").read_text())["prevalence"]
def gate(h): r=h[y].mean(); q=h.mean(); return "PASSlike" if r>=.85 and q<=.8 and r-q>=.15 else "fail"
def show(h): return f"found {h[y].sum():2d}/91 (old {h[old&y].sum():2d}/32 new {h[~old&y].sum():2d}/59) sent {h.sum():3d}/172 {gate(h)}"
for k in ("constrained","single","trio","no_context","locus_only","genome","cnape","cnvkit","split"):
    s=logit(np.clip(z[k],1e-9,1-1e-9)); f=z[k]>=pol["cuts"][k]["guarded"]
    gm=np.zeros(len(y),bool); qn=gm.copy()
    for b in (old,~old):
        m=GaussianMixture(2,n_init=20,random_state=0).fit(s[b,None]); hi=np.argmax(m.means_[:,0]); gm[b]=m.predict_proba(s[b,None])[:,hi]>=.5
        qn[b]=s[b]>=np.quantile(s[b],1-prev)      # send the CPTAC-prevalence share, per batch
    print(f"{k:12s} AUC old {roc_auc_score(y[old],s[old]):.3f} new {roc_auc_score(y[~old],s[~old]):.3f}\n   frozen cutoff     {show(f)}\n   two-group split   {show(gm)}\n   rank share {prev:.2f}   {show(qn)}")
    r=np.random.default_rng(0); res=[]
    for _ in range(300):   # how small may a batch be? draw 20 per batch
        hit=tot=0
        for b in (old,~old):
            i=r.choice(np.flatnonzero(b),20,replace=False); h=s[i]>=np.quantile(s[i],1-prev); hit+=h[y[i]].sum(); tot+=y[i].sum()
        res.append(hit/tot)
    print("   rank share, only 20 per batch: median recall %.2f, 5th pct %.2f"%(np.median(res),np.quantile(res,.05)))
# weakness: batches with very different true loss rate
r=np.random.default_rng(1); s=logit(np.clip(z["constrained"],1e-9,1-1e-9))
for p in (.2,.35,.54,.75):
    A={"rank":[],"split":[],"sentR":[],"sentS":[]}
    for _ in range(150):
        n=40; k=round(p*n); i=np.r_[r.choice(np.flatnonzero(y&~old),k,replace=k>59),r.choice(np.flatnonzero(~y&~old),n-k,replace=False)]
        a=s[i]>=np.quantile(s[i],1-prev); m=GaussianMixture(2,n_init=3,random_state=0).fit(s[i,None]); b=m.predict_proba(s[i,None])[:,np.argmax(m.means_[:,0])]>=.5
        for q,h in (("rank",a),("split",b)): A[q].append(h[y[i]].mean())
        A["sentR"].append(a.mean()); A["sentS"].append(b.mean())
    print(f"constrained, new batch, n=40, true loss rate {p}:",{q:round(float(np.mean(v)),2) for q,v in A.items()})
