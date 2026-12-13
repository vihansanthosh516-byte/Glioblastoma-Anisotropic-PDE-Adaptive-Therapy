"""Fit A23-R baselines first, then apply the locked promotion rule. No confirmation entry point."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from trackA_a23_folds import context,foldhash
from trackA_a23_cache import load
from trackA_a23_decision import COMPARATORS,EXTRA,choose,summarize,threshold
from trackA_a23_models import BASE,GRID,designs,logistic,probability,reference
from trackA_a23_rna import ROOT,require

BASEFILE=ROOT/"output/trackA_a23_baselines.json"
DEVFILE=ROOT/"output/trackA_a23_selection.json"
REGIONS=("cnvkit","copykat","rcane")


def hashfile(path):
    return sha256(path.read_bytes()).hexdigest()


def fit_group(cache,stage):
    ix,y,g,assignments,folder=context(cache)
    genes,pos,values,_=load(cache)
    x=np.log2(1+values[ix])
    base=stage=="baselines"
    local=BASE if base else EXTRA
    names=BASE+REGIONS if base else EXTRA
    if base:
        rc=cache/"rcane-discovery.npy"
        rcmeta=json.loads((ROOT/"output/trackA_a23_rcane.json").read_text())
        require(hashfile(rc)==rcmeta["cache_sha256"],"RCANE score drift")
        intensity=np.load(rc)[ix]
    else:
        require(BASEFILE.exists(),"Complete baseline pass required")
        complete=json.loads(BASEFILE.read_text())
        require(list(complete["methods"])==list(COMPARATORS) and
                complete["oof_digest"]==hashfile(folder/"baseline_oof.npz"),"Unverified baseline pass")
    risk={}
    predictions={k:np.full(len(y),np.nan) for k in names}
    if base:
        predictions["prevalence"]=np.full(len(y),np.nan)
        with np.load(folder/"elastic_oof.npz") as z:
            predictions.update({k:z[k] for k in ("genome","cnape")})
        elastic=json.loads((ROOT/"output/trackA_a23_elastic_folds.json").read_text())
        for k in ("genome","cnape"):
            require(abs(np.mean((predictions[k]-y)**2)-elastic["oof_brier"][k])<1e-12,"Elastic score drift")
    folds=[]
    fit={}
    for key,tr,va in assignments:
        rows=np.r_[tr,va]
        ref=reference(genes,pos,x[tr],not base)
        mats=designs(ref,genes,x[rows],local)
        if base:
            cnv=json.loads((folder/(key+"-cnv.json")).read_text())
            copy=json.loads((folder/(key+"-copy.meta.json")).read_text())
            require(cnv["fingerprint"]==copy["fingerprint"]==foldhash(tr,va),"Regional split mismatch")
            mats.update(cnvkit=np.asarray(cnv["scores"])[:,None],
                        copykat=np.asarray(copy["scores"])[rows,None],
                        rcane=intensity[rows,None])
        detail={"fold":key,"left":len(ref["left"]),"right":len(ref["right"]),"C":{}}
        if "_" in key:
            risk[key]={}
            for name in names:
                u=mats[name]
                risk[key][name]=[float(np.mean((probability(logistic(u[:len(tr)],y[tr],c,name),
                                                        u[len(tr):])-y[va])**2)) for c in GRID]
            continue
        if base:
            prevalence=(y[tr].sum()+1)/(len(tr)+2)
            if len(va):
                predictions["prevalence"][va]=prevalence
            else:
                fit["prevalence"]=float(prevalence)
        if not len(va):
            fit["reference"]=ref
        for name in names:
            u=mats[name]
            losses=np.mean([risk[key+"_inner"+str(i)][name] for i in range(3)],axis=0)
            c=GRID[int(np.argmin(losses))]
            model=logistic(u[:len(tr)],y[tr],c,name)
            if len(va):
                predictions[name][va]=probability(model,u[len(tr):])
            else:
                fit[name]=model
            detail["C"][name]=c
        folds.append(detail)
    require(all(np.isfinite(p).all() for p in predictions.values()),"Incomplete predictions")
    if base:
        order={k:predictions[k] for k in COMPARATORS}
        records={k:summarize(y,p,dict(original=threshold(y,p,False),guarded=threshold(y,p)))
                 for k,p in order.items()}
        np.savez(folder/"baseline_oof.npz",**order)
        (folder/"basefit.json").write_text(json.dumps(fit,allow_nan=False))
        report=dict(scope="Discovery OOF comparators before proposed fitting",n=len(y),folds=folds,
                    oof_digest=hashfile(folder/"baseline_oof.npz"),methods=records,
                    attainable_margin_wins={k:int(((y-p)**2>.02).sum()) for k,p in order.items()})
        BASEFILE.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
        print({k:round(v["brier"],5) for k,v in records.items()},report["attainable_margin_wins"])
    else:
        with np.load(folder/"baseline_oof.npz") as z:
            all_oof={k:z[k] for k in COMPARATORS}
        all_oof.update(predictions)
        result=choose(y,all_oof)
        np.savez(folder/"all_oof.npz",**all_oof)
        (folder/"additional.json").write_text(json.dumps(fit,allow_nan=False))
        result.update(scope="Discovery only. OOF policy selection is optimistic. No confirmation observed.",
                      n=len(y),folds=folds,baseline_sha256=hashfile(BASEFILE),
                      all_oof_digest=hashfile(folder/"all_oof.npz"))
        DEVFILE.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        print(result["winner"],result["eligible"],result["original_superiority_development_pass"])


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("cache",type=Path)
    parser.add_argument("stage",choices=["baselines","candidate"])
    args=parser.parse_args()
    fit_group(args.cache,args.stage)
