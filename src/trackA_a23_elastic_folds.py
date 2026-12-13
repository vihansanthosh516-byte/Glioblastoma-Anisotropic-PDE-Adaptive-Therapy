"""Nested discovery-only elastic-net comparisons and deterministic frozen projection."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import expit

from trackA_a23_rna import ROOT, require
from trackA_a23_cache import load
from trackA_a23_elastic import LAM,NEIGH,gene_map,features,glmnet,fit_quantile,project_quantile
from trackA_a23_folds import context,foldhash


def apply_elastic(frozen,x):
    scaled=project_quantile((frozen["ordered"],frozen["template"]),x[:,frozen["bg"]])
    inputs={"genome":x[:,frozen["top"]],"cnape":scaled[:,frozen["positions"]]}
    return {k:expit(z@frozen[k][1:]+frozen[k][0]) for k,z in inputs.items()}


def fit_all(cache,rscript):
    ix,y,_,assignments,folder=context(cache)
    genes,_,rna,_=load(cache)
    x=np.log2(1+rna[ix])
    mapping=gene_map(cache,genes)
    bg,sets=mapping
    directory=folder/"enet"
    jobs={}
    for key,tr,va in assignments:
        evals=va if len(va) else tr[:2]
        vals=features(x,tr,evals,mapping)
        for name,mat in vals.items():
            jobs[key,name]=(mat,y[tr],.5 if name=="genome" else .1)
        print(key,"prepared",flush=True)
    preds=glmnet(cache,rscript,jobs,directory)
    coeff={}
    for j,(key,(z,labels,_)) in enumerate(jobs.items()):
        coef=np.fromfile(directory/f"pred{j}.bin.coef",dtype="<f8").reshape(len(LAM),z.shape[1]+1)
        check=expit(z[len(labels):]@coef[:,1:].T+coef[:,0])
        require(np.allclose(check,preds[key],rtol=0,atol=1e-8),"glmnet coefficient verification")
        coeff[key]=coef
    losses={}
    scores={name:np.full(len(y),np.nan) for name in ("genome","cnape")}
    report=[]
    for key,tr,va in assignments:
        if "_" in key:
            losses[key]={k:((preds[key,k]-y[va,None])**2).mean(axis=0) for k in ["genome",*sets]}
            continue
        chosen={}
        detail=dict(fold=key,fingerprint=foldhash(tr,va))
        for name,keys in [("genome",["genome"]),("cnape",[str(n) for n in NEIGH])]:
            risk=np.array([np.mean([losses[key+"_inner"+str(i)][k] for i in range(3)],axis=0) for k in keys])
            h,m=np.unravel_index(np.argmin(risk.T),risk.T.shape)
            k=keys[m]
            chosen[name]=coeff[key,k][h]
            detail[name]=dict(penalty=float(LAM[h]),inner_brier=float(risk[m,h]),
                features=len(chosen[name])-1,neighborhood=None if k=="genome" else int(k))
            if len(va):
                scores[name][va]=preds[key,k][:,h]
            else:
                require(np.isfinite(scores[name]).all(),"Incomplete outer validation")
        report.append(detail)
        if key=="full":
            ordered,template=fit_quantile(x[:,bg])
            full=dict(bg=bg,ordered=ordered,template=template,
                      top=np.argsort(-x.var(axis=0),kind="stable")[:500],
                      positions=np.searchsorted(bg,sets[str(detail["cnape"]["neighborhood"])]),
                      **chosen)
            np.savez_compressed(folder/"elastic_fit.npz",**full)
            with np.load(folder/"elastic_fit.npz",allow_pickle=False) as z:
                projected=apply_elastic(z,x[:2])
            for name,param in detail.items():
                if name in scores:
                    k="genome" if name=="genome" else str(param["neighborhood"])
                    h=np.flatnonzero(LAM==param["penalty"]).item()
                    require(np.allclose(projected[name],preds[key,k][:,h],atol=1e-8,rtol=0),"Reload error")
    np.savez(folder/"elastic_oof.npz",**scores)
    result=dict(scope="Discovery. Stored reload checks use training rows solely for numerical equivalence.",
        all_coefficient_paths_agree=True,frozen_projection_verified=True,
        oof_brier={k:float(np.mean((p-y)**2)) for k,p in scores.items()},folds=report)
    (ROOT/"output/trackA_a23_elastic_folds.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["oof_brier"])


if __name__=="__main__":
    fit_all(Path(sys.argv[1]),sys.argv[2])
