"""Small RNA designs for A23-R. Feature choice and scaling use training rows only."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from trackA_a23_cache import load
from trackA_a23_rna import CORE,ROOT,require

GRID=(.01,.1,1.,10.)
BASE=("single","trio","unrestricted")
ADDITIONAL=("constrained","split","no_context","no_flank","locus_only","nonlocal")


def reference(genes,pos,x,match=False):
    core=[np.flatnonzero((genes.gene_name==s).to_numpy()).item() for s in CORE]
    panel=list(core)
    n=len(core)
    selected={}
    detected=(x>0).mean(0)
    med=np.median(x,axis=0)
    for sign,key in [(-1,"left"),(1,"right")]:
        ok=(pos.unique_coding & (pos.chr=="chr9") &
            (sign*pos.distance).between(750000,6000000)).to_numpy()
        ids=np.flatnonzero(ok & (detected>=.8))
        ids=ids[np.argsort(genes.index.to_numpy()[ids])]
        require(len(ids)>=5,"Insufficient training probe coverage")
        selected[key]=list(range(n,n+len(ids)))
        n+=len(ids)
        panel.extend(ids)
    if match:
        # Match in order of stable ID, globally across both sides.
        eligible=pos.unique_coding & pos.chr.isin(["chr"+str(i) for i in range(1,23) if i!=9])
        pool=np.flatnonzero(eligible.to_numpy() & (detected>=.8))
        pool=np.setdiff1d(pool,np.array(core))
        remote={}
        for i in sorted(panel[len(core):],key=lambda i:genes.index[i]):
            ranks=np.lexsort((genes.index.to_numpy()[pool],np.abs(detected[pool]-detected[i]),
                              np.abs(med[pool]-med[i])))
            choice=pool[ranks[0]]
            remote[i]=choice
            pool=pool[pool!=choice]
        for key in ("left","right"):
            ids=[remote[panel[i]] for i in selected[key]]
            selected["other_"+key]=list(range(n,n+len(ids)))
            n+=len(ids)
            panel.extend(ids)
    require(len(set(panel))==len(panel),"Overlapping RNA inputs")
    z=x[:,panel]
    q=np.percentile(z,[25,75],axis=0)
    scale=q[1]-q[0]
    scale=np.where(scale>0,scale,z.std(0))
    return dict(ids=[genes.index[i] for i in panel],median=med[panel].tolist(),
                scale=np.where(scale>0,scale,1).tolist(),**selected)


def designs(fit,genes,x,names):
    ix=genes.index.get_indexer(fit["ids"])
    require((ix[:len(CORE)]>=0).all(),"Missing core")
    z=x[:,np.maximum(ix,0)].copy()
    z[:,ix<0]=np.nan
    require(np.isfinite(z[:,:len(CORE)]).all(),"Nonfinite core")
    standardized=(z-np.array(fit["median"]))/np.array(fit["scale"])
    def flank(key):
        f=standardized[:,fit[key]]
        require((np.isfinite(f).sum(1)>=5).all(),"Insufficient observed reference")
        return np.median(np.where(np.isfinite(f),f,0),axis=1)
    a=standardized[:,0]
    b=standardized[:,1:3].mean(1)
    locus=standardized[:,:3].mean(1)
    m=standardized[:,3:6].mean(1)
    n=standardized[:,6:9].mean(1)
    d=(flank("left")+flank("right"))/2-locus
    gap=np.maximum(b-a,0)
    common=[locus,d,m,n,locus*m,locus*n]
    split=[a,b,d,m,n,a*m,a*n,gap]
    mats={}
    if "nonlocal" in names:
        control=(flank("other_left")+flank("other_right"))/2-locus
        mats["nonlocal"]=np.column_stack([a,b,control,*split[3:]])
    for k,cols in (("single",[a]),("trio",list(standardized[:,:3].T)),
                   ("unrestricted",common),("constrained",common),("split",split),
                   ("no_context",[a,b,d,gap]),("no_flank",[a,b,*split[3:]]),
                   ("locus_only",[a,b,gap])):
        if k in names:
            mats[k]=np.column_stack(cols)
    require(set(mats)==set(names),"Unknown design")
    return mats


def logistic(x,y,c,key):
    mean=x.mean(axis=0)
    sd=x.std(axis=0)
    sd=np.where(sd>0,sd,1)
    z=np.column_stack((np.ones(len(x)),(x-mean)/sd))
    bound={"constrained":1,"split":2,"nonlocal":2,"no_context":2}.get(key)
    bounds=[(None,None)]*z.shape[1]
    if bound is not None:
        bounds[bound+1]=(0,None)
    def fun(w):
        eta=z@w
        s=np.r_[0,w[1:]/c]
        return (np.logaddexp(0,eta)-eta*y).sum()+.5*s@w, z.T@(expit(eta)-y)+s
    res=minimize(fun,np.zeros(z.shape[1]),jac=True,bounds=bounds,method="L-BFGS-B",
                 options={"gtol":1e-8,"ftol":1e-14,"maxiter":1000,"maxls":80})
    g=res.jac.copy()
    if bound is not None and res.x[bound+1]<1e-9:
        g[bound+1]=min(0,g[bound+1])
    require(np.max(np.abs(g))<1e-4,"Logistic convergence failure")
    return dict(center=mean.tolist(),sd=sd.tolist(),coeff=res.x.tolist(),C=c)


def probability(fit,x):
    z=(x-np.array(fit["center"]))/np.array(fit["sd"])
    return expit(z@np.array(fit["coeff"][1:])+fit["coeff"][0])


def fixture(cache):
    genes,pos,_,_=load(cache)
    rng=np.random.default_rng(20261211)
    x=rng.normal(3,.4,(48,len(genes)))
    y=rng.integers(0,2,len(x))
    ref=reference(genes,pos,x[:32],True)
    mats=designs(ref,genes,x,BASE+ADDITIONAL)
    singleton=designs(ref,genes,x[32:33],BASE+ADDITIONAL)
    for key,z in mats.items():
        require(np.allclose(singleton[key],z[32]),"Contamination in feature construction")
        for c in GRID:
            fit=logistic(z[:32],y[:32],c,key)
            require(np.isfinite(probability(fit,z[32:])).all(),"Invalid probability")
    # Against-signal toy test forces a binding one-sided bound.
    toy=np.c_[np.zeros(len(y)),1-y]
    require(logistic(toy,y,1,"constrained")["coeff"][2]==0,"Constraint inactive")
    require(logistic(toy,y,1,"unrestricted")["coeff"][2]<0,"Unexpected free slope")
    data=dict(scope="Synthetic inputs and outcomes, discovery schema",
              columns={k:v.shape[1] for k,v in mats.items()},C=GRID,binding_constraint_checked=True,
              singleton_projection=True,distinct_input_ids=len(ref["ids"]))
    print(data)
    (ROOT/"output/trackA_a23_model_fixture.json").write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    fixture(Path(sys.argv[1]))
