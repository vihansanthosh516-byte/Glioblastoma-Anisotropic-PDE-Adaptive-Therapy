"""Nested CNVkit RNA scoring and export of the fit-only reference."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

from trackA_a23_cache import load
from trackA_a23_cnvkit import annotation, train, project
from trackA_a23_folds import context,foldhash
from trackA_a23_rna import ROOT,require


def store_fit(fit,dest):
    info,medians=fit
    arrays={k:info[k].to_numpy(str if k in ("chromosome","gene") else None)
            for k in ("chromosome","start","end","gene","gc","tx_length","weight")}
    np.savez_compressed(dest,index=info.index.to_numpy(str),norm=np.array(medians),**arrays)


def read_fit(path):
    with np.load(path,allow_pickle=False) as z:
        idx=pd.Index(z["index"],name="gene_id")
        frame=pd.DataFrame({k:z[k] for k in z.files if k not in ("index","norm")},index=idx)
        return frame,[pd.Series(m,index=idx) for m in z["norm"]]


def main(cache):
    ix,y,g,assignments,folder=context(cache)
    genes,_,_,counts=load(cache)
    data=pd.DataFrame(counts[ix].T,index=genes.index,columns=[f"A{i}" for i in range(len(y))])
    info=annotation(cache)
    report=[]
    errors=[]
    for key,tr,va in assignments:
        path=folder/(key+"-cnv.json")
        try:
            start=time.monotonic()
            if path.exists():
                item=json.loads(path.read_text())
                require(item["fingerprint"]==foldhash(tr,va),"Invalid cached fold")
            else:
                refs=data.columns[tr[g["two_copy"][tr]]].tolist()
                fit=train(cache,info,data.iloc[:,tr],refs)
                print(key,"reference",len(refs),"genes",len(fit[0]),flush=True)
                rows=np.r_[tr,va]
                scores=project(cache,fit,data.iloc[:,rows])
                item=dict(fold=key,training=len(tr),validation=len(va),reference=len(refs),genes=len(fit[0]),
                          fingerprint=foldhash(tr,va),seconds=time.monotonic()-start,scores=scores.tolist())
                if key=="full":
                    model=folder/"cnv_ref.npz"
                    store_fit(fit,model)
                    check=project(cache,read_fit(model),data.iloc[:,rows[:2]])
                    require(np.allclose(scores[:2],check,rtol=0,atol=1e-9),"Reference reload mismatch")
                    item.update(reloaded=True,sha256=sha256(model.read_bytes()).hexdigest())
                path.write_text(json.dumps(item))
            scores=np.array(item.pop("scores"))
            require(np.isfinite(scores).all() and len(scores)==len(tr)+len(va),"Incomplete score")
            report.append(item)
            print(key,"ready",round(item["seconds"],1),flush=True)
        except Exception as exc:
            import traceback
            traceback.print_exc()
            errors.append((key,str(exc)))
            if len(errors)>=2 and not report:
                break
    require(not errors,str(errors))
    (ROOT/"output/trackA_a23_cnv_folds.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]))
