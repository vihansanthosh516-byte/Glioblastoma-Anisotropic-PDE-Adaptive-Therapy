"""Try an unlabeled human discovery matrix, including reloading a training-only model."""
import json
from pathlib import Path
import sys

import numpy as np

from trackA_a23_copy import export,run
from trackA_a23_cache import load
from trackA_a23_rna import ROOT,require


def probe(cache,rscript):
    genes,_,x,_=load(cache)
    path=cache/"tpm.bin"
    export(genes,x,path)
    ix=cache/"check-set.txt"
    np.savetxt(ix,np.arange(1,33),fmt="%d")
    model=cache/"reference-check.rds"
    job=run(cache,rscript,"fit",cache/"copy-development.json",path.with_suffix(".txt"),path,model,ix)
    single=cache/"singleton.bin"
    export(genes,x[32:33],single)
    solo=run(cache,rscript,"apply",cache/"copy-single.json",single.with_suffix(".txt"),single,model)
    require(np.isclose(solo["scores"],job["scores"][32],atol=1e-10,rtol=0),"CopyKAT refit drift")
    a=np.array(job.pop("scores"))
    b=np.array(job.pop("median_scores"))
    job.update(scope="Discovery RNA only, first 32 in roster as artificial training split. Not used in CV.",
               training=32,projected=len(a)-32,reloaded_agrees=True,
               reference_sensitivity_max_abs=float(np.max(np.abs(a-b))))
    print(job)
    (ROOT/"output/trackA_a23_copy_preflight.json").write_text(json.dumps(job,indent=2)+"\n")


if __name__=="__main__":
    probe(Path(sys.argv[1]),sys.argv[2])
