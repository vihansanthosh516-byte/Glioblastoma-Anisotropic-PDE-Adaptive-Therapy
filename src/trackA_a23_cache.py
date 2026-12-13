"""Rebuild a verified numerical cache from discovery STAR files. Never serialize raw measurements to Git."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from trackA_a23_coverage import align,qc
from trackA_a23_rna import matrix, require, LOCK


def load(cache):
    folder = cache / ("rna-"+LOCK[:16])
    meta = folder/"hashes.json"
    if not meta.exists():
        genes,x,c,tags = matrix(cache)
        require(set(tags)=={"# gene-model: GENCODE v36"},"Wrong build")
        require(qc(genes,x,c).all(),"Discovery QC drift")
        pos = align(genes,cache/"genes.gz")
        folder.mkdir(exist_ok=True)
        genes.to_csv(folder/"genes.tsv",sep="\t")
        pos.to_csv(folder/"pos.tsv",sep="\t")
        np.save(folder/"x.npy",x)
        np.save(folder/"c.npy",c.astype(np.int64))
        meta.write_text(json.dumps({n:sha256((folder/n).read_bytes()).hexdigest()
                                   for n in ["genes.tsv","pos.tsv","x.npy","c.npy"]}))
    for n,h in json.loads(meta.read_text()).items():
        require(sha256((folder/n).read_bytes()).hexdigest()==h, "Corrupt cached matrix")
    return (pd.read_csv(folder/"genes.tsv",sep="\t",index_col=0),
            pd.read_csv(folder/"pos.tsv",sep="\t",index_col=0),
            np.load(folder/"x.npy",mmap_mode="r"),np.load(folder/"c.npy",mmap_mode="r"))


if __name__=="__main__":
    genes,pos,x,c = load(Path(sys.argv[1]))
    print(genes.shape,pos.shape,x.shape,c.shape,qc(genes,x,c).sum())
