"""Independent, no-tuning reconstruction of the selected discovery policy."""
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import re
import sys

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from trackA_a23_cache import load
from trackA_a23_folds import context
from trackA_a23_rna import ROOT,require,roster

SEED=20261211
CS=(.01,.1,1.,10.)


def raw_targets(cache):
    targets=[]
    kept=[]
    for i,row in enumerate(roster()):
        with (cache/"dna-dev"/row["dna"]["uuid"]).open() as f:
            matches=[r for r in csv.reader(f,delimiter="\t") if r[1]=="CDKN2A"]
        require(len(matches)==1 and matches[0][0].split(".")[0]=="ENSG00000147889","Gene row mismatch")
        v=[int(a) for a in matches[0][-3:]]
        if max(v)==0 or min(v)>0:
            kept.append(i)
            targets.append(int(max(v)==0))
    return np.array(kept),np.array(targets)


def eligible(cache,genes):
    # Rebuild with doubled integer midpoints, counting duplicate names and identifiers.
    hits=[]
    ids=Counter()
    symbols=Counter()
    with gzip.open(cache/"genes.gz","rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            r=line.split("\t")
            if r[2]!="gene":
                continue
            info=dict(re.findall('([a-z_]+) "([^"]+)"', r[8]))
            gene=info["gene_id"].split(".")[0]
            name=info["gene_name"]
            ids[gene]+=1
            symbols[name]+=1
            if r[0]=="chr9" and info["gene_type"]=="protein_coding":
                hits.append((gene,name,int(r[3])+int(r[4])-21967752-21995301))
    col={g:i for i,g in enumerate(genes.index)}
    return [[col[g] for g,n,d in hits if g in col and ids[g]==symbols[n]==1
             and genes.loc[g,"gene_name"]==n and 1500000<=sign*d<=12000000] for sign in [-1,1]]


def make(x,train,core,sides):
    left,right=([j for j in side if np.count_nonzero(x[train,j])*5>=4*len(train)] for side in sides)
    require(min(len(left),len(right))>=5,"Missing controls")
    a=x[:,core+left+right]
    q25,center,q75=np.quantile(a[train],[.25,.5,.75],axis=0)
    scale=q75-q25
    scale=np.where(scale>0,scale,a[train].std(axis=0))
    scale[scale==0]=1
    z=(a-center)/scale
    locus=z[:,:3].mean(axis=1)
    m=z[:,3:6].mean(axis=1)
    n=z[:,6:9].mean(axis=1)
    d=(np.median(z[:,9:9+len(left)],axis=1)+np.median(z[:,9+len(left):],axis=1))/2-locus
    design=np.c_[locus,d,m,n,m*locus,n*locus]
    return StandardScaler().fit(design[train]).transform(design)


def predict(z,train,valid,y,c):
    def fit(cols):
        model=LogisticRegression(solver="lbfgs",C=c,tol=1e-10,max_iter=2000)
        model.fit(z[train][:,cols],y[train])
        return model,model.predict_proba(z[valid][:,cols])[:,1]
    model,p=fit([0,1,2,3,4,5])
    if model.coef_[0,1]<0:
        _,p=fit([0,2,3,4,5])
    return p


def main(cache):
    ix,y,_,_,folder=context(cache)
    raw_ix,raw_y=raw_targets(cache)
    require(np.array_equal(raw_ix,ix) and np.array_equal(raw_y,y),"DNA disposition disagreement")
    genes,_,rna,_=load(cache)
    core=[np.flatnonzero((genes.gene_name==s).to_numpy()).item() for s in
          ("CDKN2A","CDKN2B","MTAP","PTPRC","AIF1","LST1","RBFOX3","SNAP25","SYT1")]
    sides=eligible(cache,genes)
    x=np.log1p(rna[ix])/np.log(2)
    out=np.zeros(len(y))
    constants=[]
    folds=StratifiedKFold(n_splits=5,shuffle=True,random_state=SEED)
    for tr,va in folds.split(x,y):
        risk=[]
        for a,b in StratifiedKFold(3,shuffle=True,random_state=SEED).split(x[tr],y[tr]):
            u,v=tr[a],tr[b]
            z=make(x,u,core,sides)
            risk.append([np.mean((predict(z,u,v,y,c)-y[v])**2) for c in CS])
        best=CS[np.mean(risk,axis=0).argmin()]
        constants.append(best)
        out[va]=predict(make(x,tr,core,sides),tr,va,y,best)
    dev=json.loads((ROOT/"output/trackA_a23_selection.json").read_text())
    require(dev["winner"]=="constrained","Unexpected selected model")
    require(constants==[r["C"]["constrained"] for r in dev["folds"][:-1]],"Penalty drift")
    with np.load(folder/"all_oof.npz") as p:
        expected=p["constrained"]
        maxdiff=float(np.max(abs(out-expected)))
        free_diff=float(np.max(abs(expected-p["unrestricted"])))
    cut=np.sort(out[y==1])[-int(np.ceil(.95*y.sum()))]
    chosen=out>=cut
    require(maxdiff<1e-5 and np.array_equal(chosen,expected>=dev["cuts"]["constrained"]["guarded"]),
            "Selection not reproduced")
    report=dict(scope="Independent discovery replay using sklearn logistic fits and independent DNA, gene and fold parsing.",
                raw_label_check=True,fold_C=constants,maximum_abs_probability_difference=maxdiff,
                max_constrained_unconstrained_gap=free_diff,referral_decisions_identical=True,
                selected=int(chosen.sum()),positives_selected=int(y[chosen].sum()),
                eligible=len(y),brier=float(np.mean((out-y)**2)))
    print(report)
    (ROOT/"output/trackA_a23_replay.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]))
