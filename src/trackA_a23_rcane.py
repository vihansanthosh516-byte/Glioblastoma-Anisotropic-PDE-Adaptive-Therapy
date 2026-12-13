"""Frozen TCGA RCANE predictions. Patient-level tensors stay in the local cache."""
from hashlib import sha256
import io
import json
from pathlib import Path
import struct
import sys
import time
import zipfile
import zlib

import numpy as np

from trackA_a23_rna import ROOT, require
from trackA_a23_cache import load

PINS = json.loads((ROOT/"output/trackA_a23_fixture.json").read_text())["sha256"]


def checked(cache,name):
    buf=(cache/name).read_bytes()
    require(sha256(buf).hexdigest()==PINS[name], "RCANE artifact mismatch "+name)
    return buf


def artifact(cache,name,key):
    raw=(cache/name).read_bytes()
    z=zipfile.ZipFile(io.BytesIO(checked(cache,"tail")))
    item,=[m for m in z.infolist() if key in m.filename]
    start=30+sum(struct.unpack_from("<HH",raw,26))
    data=zlib.decompress(raw[start:start+item.compress_size],-15)
    require(len(data)==item.file_size and zlib.crc32(data)==item.CRC and
            sha256(data).hexdigest()==PINS[item.filename], "Wrong checkpoint or graph")
    return io.BytesIO(data)


def infer(cache, genes, logx, validate=False):
    import torch
    checked(cache,"model/model_architecture.py")
    checked(cache,"model/utils_model.py")
    sys.path.insert(0,str(cache))
    from model.utils_model import prepare_masking, prepare_graphs_by_cohorts
    torch.set_num_threads(2)
    torch.manual_seed(20261211)
    model=torch.load(artifact(cache,"checkpoint.range","20241017"),map_location="cpu",weights_only=False).eval()
    edges=torch.load(artifact(cache,"edge","edge_indices"),map_location="cpu",weights_only=True)
    names=np.loadtxt(io.BytesIO(checked(cache,"gene_names_in_segments.csv")),delimiter=",",dtype=str)
    segment,=np.where(names=="CDKN2A")[0]
    lookup={g:k for k,g in enumerate(genes.gene_name) if isinstance(g,str)}
    for g in genes.gene_name[genes.gene_name.duplicated(False)]:
        lookup.pop(g,None)
    ix=np.array([lookup.get(g,-1) for g in names.ravel()]).reshape(names.shape)
    require(ix[segment][names[segment]=="CDKN2A"].item()>=0,"Missing CDKN2A")
    missing=torch.tensor(ix<0)
    cohort_id=list(model.cancer_types).index("GBM")
    def batch(x):
        rna=torch.as_tensor(x[:,ix],dtype=torch.float32).contiguous()
        rna[:,missing]=0
        cohort=torch.full((len(x),),cohort_id,dtype=torch.int64)
        pos,neg=[prepare_graphs_by_cohorts(cohort,[edges[sign][c] for c in model.cancer_types],"cpu")
                 for sign in ("positive","negative")]
        mask=prepare_masking(rna,missing,0.,"cpu")
        with torch.inference_mode():
            value=model(rna,cohort,pos,neg,mask)[:,segment].detach().numpy().copy()
        return value
    scores=np.concatenate([batch(logx[i:i+4]) for i in range(0,len(logx),4)])
    require(np.isfinite(scores).all(), "Invalid RCANE scores")
    if validate:
        require(np.allclose(batch(logx[:1]),scores[:1],atol=1e-5,rtol=0),"RCANE batch drift")
    return scores,dict(total_slots=int(ix.size),masked_slots=int(missing.sum()),
                       locus_segment=int(segment),locus_matched=int((ix[segment]>=0).sum()))


if __name__=="__main__":
    cache=Path(sys.argv[1])
    genes,_,x,_=load(cache)
    start=time.monotonic()
    values,details=infer(cache,genes,np.log2(1+x),True)
    np.save(cache/"rcane-discovery.npy",values)
    result=dict(scope="Discovery RNA only. No DNA, calibration or discrimination.",
                n_finite=int(np.isfinite(values).sum()),schema=details,singleton_agrees=True,
                seconds=time.monotonic()-start,checkpoint_sha256=next(v for k,v in PINS.items() if "20241017" in k),
                cache_sha256=sha256((cache/"rcane-discovery.npy").read_bytes()).hexdigest())
    print(result)
    (ROOT/"output/trackA_a23_rcane.json").write_text(json.dumps(result,indent=2)+"\n")
