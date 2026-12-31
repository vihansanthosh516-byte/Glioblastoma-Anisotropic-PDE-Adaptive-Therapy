"""Freeze the three-gene pan-cancer rule from TCGA development data only. Refuses to overwrite.
    python src/trackA_pancan_freeze.py DEV_CACHE"""
import json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import beta
from sklearn.linear_model import LogisticRegression
from trackA_a23_apply import RELEASE
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"output/trackA_pancan_release/model.json"
G=["CDKN2A","CDKN2B","MTAP"]; IDS=["ENSG00000147889","ENSG00000147883","ENSG00000099810"]
def data(cache):
    idx=pd.read_csv(RELEASE/"genes.tsv",sep="\t",index_col=0).index; ix=[idx.get_loc(i) for i in IDS]; D={}
    for p in json.loads((cache/"list.json").read_text()):
        z=np.load(cache/(p+".npz")); d=z["dna"][:,0]; lo,hi=d[:,1],d[:,2]; u=np.isfinite(d).all(1)&((hi==0)|(lo>=1))
        D[p]=(np.log2(1+z["tpm"][:,ix].astype(float))[u],(hi[u]==0).astype(int))
    return D
def fit(D,cols):
    X=np.vstack([D[p][0][:,cols] for p in D]); y=np.concatenate([D[p][1] for p in D]); m=LogisticRegression(C=1.,max_iter=5000).fit(X,y); w,b=m.coef_[0],float(m.intercept_[0])
    cuts={p:float(np.quantile((D[p][0][:,cols]@w+b)[D[p][1]==1],.10)) for p in D}
    return dict(genes=[G[c] for c in cols],ids=[IDS[c] for c in cols],coef=w.tolist(),intercept=b,cutoff=float(np.mean(list(cuts.values()))),per_cancer_cutoffs=cuts)
if __name__=="__main__":
    D=data(Path(sys.argv[1])); loco={}
    for p in D:
        m=fit({q:D[q] for q in D if q!=p},[0,1,2]); h=D[p][0]@np.array(m["coef"])+m["intercept"]>=m["cutoff"]; y=D[p][1]; loco[p]=dict(n=len(y),losses=int(y.sum()),recall=float(h[y==1].mean()),sent=float(h.mean()))
    r=np.array([v["recall"] for v in loco.values()]); rng=np.random.default_rng(20261230); k=[]
    for _ in range(20000): q=rng.choice(r,5); k.append(rng.binomial(40,q).sum())
    k=np.array(k); lb=beta.ppf(.05,k,200-k+1)
    o=dict(input="log2(1+TPM), GDC STAR counts, GENCODE v36",development="Nine TCGA cancers, ASCAT3 whole-gene loss. No CPTAC non-GBM value read.",rule="Send to DNA testing when score >= cutoff",
      cutoff_method="Mean over the nine cancers of the score at which 90% of that cancer's losses are found",trio=fit(D,[0,1,2]),cdkn2a_alone=fit(D,[0]),leave_one_cancer_out=loco,
      planning_simulation=dict(assumption="5 evaluable sites, 40 losses each, true recall drawn from the nine leave-one-out values",p_recall_ge_085=float((k/200>=.85).mean()),p_recall_and_lower_bound=float(((k/200>=.85)&(lb>=.80)).mean())))
    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("x",encoding="utf-8") as f: f.write(json.dumps(o,indent=1)+"\n")
    print(json.dumps(o,indent=1))
