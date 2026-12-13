"""Patient folds and CopyKAT fits. Fold membership always indexes the common eligible rows."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from sklearn.model_selection import StratifiedKFold

from trackA_a23_decision import SEED
from trackA_a23_labels import discovery
from trackA_a23_rna import ROOT,require
from trackA_a23_cache import load
from trackA_a23_copy import export,run


def splits(y):
    all_ix=np.arange(len(y))
    def parts(ix,n):
        cv=StratifiedKFold(n_splits=n,shuffle=True,random_state=SEED)
        for a,b in cv.split(ix,y[ix]):
            yield ix[a],ix[b]
    for i,(tr,va) in enumerate([*parts(all_ix,5),(all_ix,np.array([],dtype=int))]):
        name=f"fold{i}" if i<5 else "full"
        for j,(ta,tb) in enumerate(parts(tr,3)):
            yield f"{name}_inner{j}",ta,tb
        yield name,tr,va


def context(cache):
    ix,y,groups,report=discovery(cache)
    pinned=json.loads((ROOT/"output/trackA_a23_discovery_qc.json").read_text())
    require(report["discovery_floor"] and report["label_digest"]==pinned["label_digest"],"Discovery drift")
    assignments=list(splits(y))
    for name,tr,va in assignments:
        require(len(set(tr)&set(va))==0 and len(tr)>=32 and
                len(set(y[tr]))==2 and groups["two_copy"][tr].sum()>=2,"Invalid fold "+name)
        if "_" in name:
            outer=next(t for k,t,v in assignments if k==name.split("_")[0])
            require(set(outer)==set(tr)|set(va),"Inner fold leakage")
    for prefix in ["fold",*[f"fold{i}_inner" for i in range(5)],"full_inner"]:
        blocks=[va for name,tr,va in assignments if name.startswith(prefix) and name[len(prefix):].isdigit()]
        parent=range(len(y)) if prefix in {"fold","full_inner"} else next(
            tr for k,tr,_ in assignments if k==prefix.split("_")[0])
        require(sorted(np.concatenate(blocks))==sorted(parent),"Incomplete validation")
    folder=cache/("folds-"+report["label_digest"][:14])
    folder.mkdir(exist_ok=True)
    return ix,y,groups,assignments,folder


def foldhash(tr,va):
    return sha256(json.dumps([tr.tolist(),va.tolist()]).encode()).hexdigest()


def copy_jobs(cache,rscript,workers):
    ix,y,groups,assignments,folder=context(cache)
    genes,_,x,_=load(cache)
    data=folder/"discovery.bin"
    export(genes,x[ix],data)

    def do(job):
        key,tr,va=job
        path=folder/(key+"-copy.json")
        meta=folder/(key+"-copy.meta.json")
        model=folder/(key+"-copy.rds")
        ids=folder/(key+"-training.txt")
        fingerprint=foldhash(tr,va)
        if meta.exists():
            out=json.loads(meta.read_text())
            require(out["fingerprint"]==fingerprint and
                    sha256(model.read_bytes()).hexdigest()==out["model_sha"],"Cached split drift")
        else:
            np.savetxt(ids,tr+1,fmt="%d")
            print(key,"training",len(tr),"reference",int(groups["two_copy"][tr].sum()),flush=True)
            out=run(cache,rscript,"fit",path,data.with_suffix(".txt"),data,model,ids)
            require(len(out["scores"])==len(y),"Incomplete CopyKAT predictions")
            out.update(fingerprint=fingerprint,model_sha=sha256(model.read_bytes()).hexdigest())
            meta.write_text(json.dumps(out))
        print(key,"verified","iteration limits",out["iteration_limits"],flush=True)
        return dict(key=key,training=len(tr),validation=len(va),exact_two=int(groups["two_copy"][tr].sum()),
            validation_status="fit" if not len(va) else "held out",
            median_reference_max_delta=float(np.max(np.abs(np.subtract(out["scores"],out["median_scores"])))),
            **{k:out[k] for k in ("warning","segments","retained","genes_in_bin","reference_size",
                                  "seconds","iteration_limits","fingerprint","model_sha")})
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs={pool.submit(do,j):j[0] for j in assignments}
        errors=[]
        results={}
        for f in as_completed(jobs):
            try:
                results[jobs[f]]=f.result()
            except Exception as exc:
                errors.append(jobs[f])
                print(jobs[f],"failed",str(exc),flush=True)
    require(not errors,"Failed jobs "+str(errors))
    out={"scope":"Discovery only. Reference sensitivity at fixed breakpoints. Iteration limits are warnings.",
         "folds":[results[k] for k,_,_ in assignments]}
    (ROOT/"output/trackA_a23_copy_folds.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    copy_jobs(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
