"""Frozen A23-R projections. No outcome parsing or parameter estimation in this module."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd

from trackA_a23_cnv_folds import read_fit
from trackA_a23_cnvkit import project
from trackA_a23_copy import export,run
from trackA_a23_decision import COMPARATORS,EXTRA
from trackA_a23_elastic_folds import apply_elastic
from trackA_a23_models import BASE,designs,probability
from trackA_a23_rcane import infer
from trackA_a23_rna import CORE,ROOT,parse_star,require,verified

RELEASE=ROOT/"output/trackA_a23_release"
SCHEME=RELEASE/"policy.json"


def read_rna(folder,rows):
    genes=pd.read_csv(RELEASE/"genes.tsv",sep="\t",index_col=0)
    mandatory=genes.index[genes.gene_name.isin(CORE)]
    require(len(mandatory)==len(CORE),"Wrong schema")
    chosen=[]
    tpm=[]
    counts=[]
    reasons=Counter()
    for i,row in enumerate(rows):
        spec=row["rna"]
        path=folder/spec["uuid"]
        require(verified(path,spec),"RNA cache mismatch")
        frame,tag=parse_star(path)
        require(tag=="# gene-model: GENCODE v36","Unexpected annotation release")
        if len(mandatory.difference(frame.index)):
            reasons["missing core"]+=1
            continue
        require(not len(genes.index.difference(frame.index)),"Change in STAR probe coverage")
        df=frame.reindex(genes.index)
        require(genes.equals(df[["gene_name","gene_type"]]),"Incompatible gene annotation")
        x=df.tpm_unstranded.to_numpy(float)
        c=df.unstranded.to_numpy(float)
        if (not np.isfinite(x).all() or (x<0).any() or abs(x.sum()-1e6)>=1e4 or
                not np.isfinite(c).all() or (c<0).any() or c.sum()<=0 or (c!=np.floor(c)).any()):
            reasons["normalization"]+=1
            continue
        chosen.append(i)
        tpm.append(x)
        counts.append(c)
    return genes,np.stack(tpm),np.stack(counts),np.array(chosen),dict(reasons)


def panel(genes,logx):
    base=json.loads((RELEASE/"basefit.json").read_text())
    additional=json.loads((RELEASE/"additional.json").read_text())
    results={"prevalence":np.full(len(logx),base["prevalence"])}
    for names,fit in [(BASE,base),(EXTRA,additional)]:
        z=designs(fit["reference"],genes,logx,names)
        for name,design in z.items():
            results[name]=probability(fit[name],design)
    return results


def predict(cache,rscript,genes,x,counts,tmp):
    tmp.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    base=json.loads((RELEASE/"basefit.json").read_text())
    logx=np.log2(1+x)
    scores=panel(genes,logx)
    with np.load(RELEASE/"elastic_fit.npz",allow_pickle=False) as frozen:
        scores.update(apply_elastic(frozen,logx))
    print("Direct RNA models projected",flush=True)
    rc,matched=infer(cache,genes,logx,validate=True)
    print("RCANE projected",flush=True)
    path=tmp/"tpm.bin"
    export(genes,x,path)
    copy=run(cache,rscript,"apply",tmp/"copy_projection.json",path.with_suffix(".txt"),path,RELEASE/"full-copy.rds")
    print("CopyKAT projected",flush=True)
    projected=project(cache,read_fit(RELEASE/"cnv_ref.npz"),
                      pd.DataFrame(counts.T,index=genes.index,columns=[f"A{i}" for i in range(len(x))]))
    print("CNVkit projected",flush=True)
    for k,values in [("cnvkit",projected),("copykat",copy["scores"]),("rcane",rc)]:
        scores[k]=probability(base[k],np.array(values).reshape(-1,1))
    require(set(scores)==set(COMPARATORS+EXTRA),"Incomplete methods")
    require(all(a.shape==(len(x),) and np.isfinite(a).all() and a.min()>=0 and a.max()<=1
                for a in scores.values()),"Invalid prediction")
    details=dict(n=len(x),methods=len(scores),rcane=matched,copykat_bin=copy["genes_in_bin"],
        copykat_reference_warning=copy["warning"],runtime_seconds=time.monotonic()-start)
    return {k:scores[k] for k in COMPARATORS+EXTRA},details


def score_digest(scores):
    h=sha256()
    for k in sorted(scores):
        h.update(k.encode())
        h.update(np.asarray(scores[k],dtype="<f8").tobytes())
    return h.hexdigest()
