"""Verify pinned CopyKAT components. Score training and held-out RNA separately."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from trackA_a23_rna import ROOT, require

REV = "01924c0999bb660064da8d3e1561615ac6efb76f"
PINS = {
    "data/sysdata.rda":"d60ede403ae06bff77f0ed01eca64fb382e350c6b7d8ef5b0057ffd8d1f6ca9d",
    "R/CNA.MCMC.R":"8037646a3118a373f13e4b86407b57d2e485fb3bf8332c9598ce1e54223c0b75",
    "R/baseline.norm.cl.R":"5de5884211e6f52e9ea0a5188916d6ef62a7b0a17bc329f7354fefafb47dc3cb",
    "R/baseline.GMM.R":"754b5227a106edbbd1a1680a22989ac1dec65f90574d2cefac33b8242215e326"
}


def run(cache, rscript, job, dest, *paths):
    for name, digest in PINS.items():
        require(sha256((cache/f"copykat-{REV}"/name).read_bytes()).hexdigest() == digest, "Wrong CopyKAT "+name)
    for filename,expected in [
        ("mixtools-src.tar.gz","9aa341d85e418d481105da267f92a3def4504f7c143583617770c5d6aa8c97c1"),
        ("mixtools/libs/x64/mixtools.dll","ba07908d9b1f330b3eb6f06969ed05de626be2f6d8219d4454e27b2480638078")]:
        require(sha256((cache/filename).read_bytes()).hexdigest()==expected,"Mixture component drift")
    start = time.monotonic()
    cmd = [rscript,"--vanilla","-",cache,job,dest,*paths]
    with (cache/(dest.stem+"-copy.log")).open("w") as out:
        subprocess.run(cmd,input=Path(__file__).with_name("trackA_a23_copykat.R").read_bytes(),
                       stdout=out,stderr=subprocess.STDOUT,check=True)
    log = (cache/(dest.stem+"-copy.log")).read_text(errors="replace")
    result = json.loads(dest.read_text())
    result.update(seconds=time.monotonic()-start,iteration_limits=log.count("NOT CONVERGENT"),
                  revision=REV,source_sha256=PINS)
    require(np.isfinite(result["scores"]).all(),"Nonfinite CopyKAT score")
    return result


def export(genes,tpm,path):
    symbols=genes.gene_name
    ok=(symbols.notna() & ~symbols.duplicated(False)).to_numpy()
    path.with_suffix(".txt").write_text("\n".join(symbols[ok])+"\n")
    tpm[:,ok].astype("<f8").tofile(path)


if __name__=="__main__":
    cache=Path(sys.argv[1])
    result = run(cache,sys.argv[2],"fixture",cache/"artificial.json")
    result.update(scope="Artificial bulk TPM. No patient prediction.",
        limitation="The reference mixture may reach its iteration limit. Inspect iteration_limits.",
        adaptation="Training-only baseline and breakpoints. Conditional posterior mean at projection.")
    print(result)
    (ROOT/"output/trackA_a23_copykat.json").write_text(json.dumps(result,indent=2)+"\n")
