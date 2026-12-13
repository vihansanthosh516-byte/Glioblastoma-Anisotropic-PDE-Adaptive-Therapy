"""CNAPE glioma gene-level and genome-wide glmnet features fit inside each training split."""
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np
from scipy.stats import rankdata

from trackA_a23_rna import ROOT, TARGET, require
from trackA_a23_cache import load

LAM = np.array([1,.3,.1,.03,.01,.003,.001,.0003,.0001])
NEIGH = [10,25,50,100]


def gene_map(cache,genes):
    pin=json.loads((ROOT/"output/trackA_a23_fixture.json").read_text())["sha256"]
    for name in ("hg19.gz","CDKN2A_string_interactions.tsv"):
        require(sha256((cache/name).read_bytes()).hexdigest()==pin[name],"CNAPE input drift")
    old={}
    with gzip.open(cache/"hg19.gz","rt") as stream:
        for g in csv.DictReader(stream,delimiter="\t"):
            old.setdefault(g["genename"],(g["chr"],int(g["start"])+int(g["end"]),g["geneid"].split(".")[0]))
    chrom,center,_=old["CDKN2A"]
    neighbors=sorted((g for g in old if old[g][0]==chrom),key=lambda g:abs(old[g][1]-center))
    lines=(cache/"CDKN2A_string_interactions.tsv").read_text().splitlines()[1:]
    string=sorted({s for line in lines for s in line.split("\t")[:2]})
    stable={s:i for i,s in enumerate(genes.index)}
    unique={s:i for i,s in enumerate(genes.gene_name) if isinstance(s,str)}
    for s in genes.gene_name[genes.gene_name.duplicated(False)]:
        unique.pop(s,None)
    mapping={s:stable.get(old[s][2],unique.get(s)) for s in old}
    mapped={s:i for s,i in mapping.items() if i is not None}
    background=np.unique(list(mapped.values()))
    sets={str(n):np.unique([mapped[g] for g in neighbors[:n]+string if g in mapped]) for n in NEIGH}
    for ids in sets.values():
        require(genes.index.get_loc(TARGET) in ids, "No CNAPE target")
    return background,sets


def fit_quantile(x):
    # The glioma example passes patients as rows to normalize.quantiles,
    # so each gene column gets the training mean order statistic at each rank.
    ordered=np.sort(x,axis=0)
    return ordered,ordered.mean(axis=1)


def project_quantile(fit,x):
    ordered,template=fit
    # Compute mid-ranks against the fixed training columns. No cross-sample centering.
    values=np.empty_like(x,dtype=float)
    axis=np.arange(len(template))
    for i,row in enumerate(x):
        less=(ordered<row).sum(axis=0)
        equal=(ordered==row).sum(axis=0)
        values[i]=np.interp(less+(equal-1)*.5,axis,template)
    return (values-values.mean(axis=1,keepdims=True))/np.maximum(values.std(axis=1,ddof=1,keepdims=True),1e-12)


def features(x,tr,va,mapping):
    bg,sets=mapping
    rows=np.r_[tr,va]
    train=x[tr]
    var=train.var(axis=0)
    # Original assay order deterministically resolves variance ties.
    top=np.argsort(-var,kind="stable")[:500]
    xbg=x[np.ix_(rows,bg)]
    fit=fit_quantile(xbg[:len(tr)])
    scaled=project_quantile(fit,xbg)
    out={"genome":x[np.ix_(rows,top)]}
    out.update({name:scaled[:,np.searchsorted(bg,ids)] for name,ids in sets.items()})
    return out


def glmnet(cache,rscript,jobs,folder):
    # jobs are pairs (design matrix with training rows first, training labels)
    folder.mkdir(parents=True,exist_ok=True)
    queue=[]
    for j,(key,(x,y,alpha)) in enumerate(jobs.items()):
        path=folder/f"matrix{j}.bin"
        x.astype("<f8").tofile(path)
        queue.append(dict(x=path.as_posix(),rows=len(x),cols=x.shape[1],y=y.astype(int).tolist(),
                          alpha=alpha,pred=(folder/f"pred{j}.bin").as_posix()))
    spec=folder/"jobs.json"
    spec.write_text(json.dumps(queue))
    script=Path(__file__).with_name("trackA_a23_glmnet.R")
    with (folder/"glmnet.log").open("w") as log:
        subprocess.run([rscript,"--vanilla","-",cache,spec],input=script.read_bytes(),
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    results={}
    for key,job in zip(jobs,queue,strict=True):
        p=np.fromfile(job["pred"],dtype="<f8").reshape(job["rows"]-len(job["y"]),len(LAM))
        require(np.isfinite(p).all() and p.min()>=0 and p.max()<=1,"Invalid glmnet predictions")
        results[key]=p
    return results


def main(cache,rscript):
    start=time.monotonic()
    genes,_,_,_=load(cache)
    mapping=gene_map(cache,genes)
    bg,sets=mapping
    rng=np.random.default_rng(20261211)
    x=np.log2(1+rng.poisson(2,(36,len(genes))))
    y=np.tile([0,1],16)
    tr=np.arange(32)
    va=np.arange(32,36)
    jobs=features(x,tr,va,mapping)
    mini=x[:32,:120]
    fit=fit_quantile(mini)
    direct=np.interp(rankdata(mini,axis=0)-1,np.arange(32),np.sort(mini,axis=0).mean(1))
    direct=(direct-direct.mean(1,keepdims=True))/direct.std(1,ddof=1,keepdims=True)
    require(np.allclose(direct,project_quantile(fit,mini)), "Training midranks differ")
    singleton=features(x,tr,va[:1],mapping)
    require(all(np.allclose(v[:33],singleton[k]) for k,v in jobs.items()), "Projection depends on peers")
    preds=glmnet(cache,rscript,{k:(v,y,.5 if k=="genome" else .1) for k,v in jobs.items()},cache/"elastic-smoke")
    result=dict(scope="Synthetic counts and labels. Discovery gene identifiers for coverage.",
        background=len(bg),features={k:genes.index[v].tolist() for k,v in sets.items()},
        direct_rank_check=True,independent_projection=True,lambda_values=LAM.tolist(),
        pred_shapes={k:list(v.shape) for k,v in preds.items()},seconds=time.monotonic()-start)
    print(len(bg),{k:len(v) for k,v in sets.items()},result["pred_shapes"])
    (ROOT/"output/trackA_a23_elastic.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2])
