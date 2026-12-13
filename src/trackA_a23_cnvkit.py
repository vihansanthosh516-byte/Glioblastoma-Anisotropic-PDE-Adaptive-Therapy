"""Fit CNVkit RNA preprocessing on a training subset and project new specimens separately."""
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys
import time
import types

import numpy as np
import pandas as pd

from trackA_a23_rna import ROOT, TARGET, require

INFO_SHA = "8678239e81fa7713356937237e4d59c1b598b1fe9190b36f69cb146f10c2f449"


def modules(cache):
    # No native pysam wheel for this Windows interpreter. Refuse any BAM/VCF call.
    # Its unused import occurs unconditionally in the CNVkit package initializer.
    if str(cache/"cnv") not in sys.path:
        sys.path.insert(0,str(cache/"cnv"))
    if "pysam" not in sys.modules and importlib.util.find_spec("pysam") is None:
        class Unsupported(types.ModuleType):
            def __getattr__(self, key):
                if key.startswith("__"):
                    raise AttributeError(key)
                raise RuntimeError("BAM and VCF functions unavailable in RNA-only runtime")
        sys.modules["pysam"] = Unsupported("pysam")
    import cnvlib
    from cnvlib import rna
    from cnvlib.segmentation import do_segmentation
    require(cnvlib.__version__=="0.9.13","Wrong CNVkit")
    return rna,do_segmentation


def annotation(cache):
    rna,_ = modules(cache)
    path = cache/"ensembl-gene-info.hg38.tsv"
    require(sha256(path.read_bytes()).hexdigest() == INFO_SHA, "Wrong gene map")
    saved = cache/"cnvkit-genes.tsv"
    if not saved.exists():
        info = rna.load_gene_info(str(path),None)
        info = info[info.chromosome.isin([str(i) for i in range(1,23)]+["X","Y"])]
        info = info.dropna(subset=["tx_length","gene","gc","start","end"])
        info.to_csv(saved,sep="\t")
    require(sha256(saved.read_bytes()).hexdigest()=="8db5dad360514bb52a8d2e48df87ad53b770dbf526bb183a6e33d06a2dd2b73b",
            "Parsed CNVkit map drift")
    info = pd.read_csv(saved,sep="\t",dtype={"chromosome":str},index_col="gene_id")
    require(info.loc[TARGET,"gene"]=="CDKN2A" and info.loc[TARGET,"chromosome"]=="9", "Missing locus")
    return info


def train(cache, info, counts, ref_ids):
    rna,_ = modules(cache)
    require(len(ref_ids)>=2 and set(ref_ids)<=set(counts.columns), "Too few training reference cases")
    sc = rna.filter_probes(counts)
    sc = sc.loc[sc[ref_ids].median(axis=1)>0]
    gi, sc, actual = rna.align_gene_info_to_samples(info,sc,None,ref_ids)
    depths = sc.divide(gi.tx_length,axis=0)
    medians = []
    for _ in range(4):
        depths = depths.divide(depths.quantile(.75),axis=1)
        medians.append(depths.median(axis=1))
        depths = depths.divide(medians[-1],axis=0)
    medians.append(depths[ref_ids].median(axis=1))
    transformed = rna.safe_log2(depths.divide(medians[-1],axis=0),rna.NULL_LOG2_COVERAGE)
    require(np.isfinite(transformed.to_numpy()).all() and
            np.allclose(transformed,actual,atol=1e-9,rtol=0), "Training normalization differs from CNVkit")
    return gi,medians


def project(cache, fit, counts):
    rna,segment = modules(cache)
    gi,medians = fit
    sc = counts.loc[gi.index]
    depths = sc.divide(gi.tx_length,axis=0)
    for median in medians[:-1]:
        depths = depths.divide(depths.quantile(.75),axis=1).divide(median,axis=0)
    ratios = rna.safe_log2(depths.divide(medians[-1],axis=0),rna.NULL_LOG2_COVERAGE)
    require(np.isfinite(ratios.to_numpy()).all(),"Invalid projection")
    scores = []
    for cnr in rna.attach_gene_info_to_cnr(sc,ratios,gi):
        corrected = rna.correct_cnr(cnr, True, True, 3, None)
        # CNVkit segments by chromosome arm. Only chr9 contributes to this endpoint.
        chr9 = corrected[corrected["chromosome"]=="9"]
        chr9.sort()
        seg = segment(chr9,method="haar",processes=1).data
        lengths = (np.minimum(seg.end,21995301)-np.maximum(seg.start,21967751)).clip(lower=0)
        require(lengths.sum()>0,"No CNVkit overlap")
        score = np.average(seg.log2,weights=lengths)
        require(np.isfinite(score),"Nonfinite CNVkit score")
        scores.append(score)
    return np.array(scores)


def fixture(cache):
    start = time.monotonic()
    info = annotation(cache)
    rng = np.random.default_rng(20261211)
    counts = pd.DataFrame(rng.poisson(80,size=(len(info),16)),index=info.index,
                          columns=[f"x{i}" for i in range(16)])
    # Broad artificial decrease in chromosome 9 read depth only.
    counts.loc[info.chromosome=="9","x14"] //= 5
    fit = train(cache,info,counts.iloc[:,:14],list(counts.columns[:7]))
    scores = project(cache,fit,counts.iloc[:,14:])
    standalone = project(cache,fit,counts.iloc[:,14:15])
    require(np.allclose(standalone,scores[0],rtol=0,atol=1e-10), "Other test specimens changed projection")
    require(scores[0]<scores[1],"No response to artificial loss")
    output = dict(scope="Artificial count fixture only",version="0.9.13",segment="haar",
        genes=len(info),target=TARGET,map_sha256=INFO_SHA,
        parsed_map_sha256=sha256((cache/"cnvkit-genes.tsv").read_bytes()).hexdigest(),
        training_normalization_checked=True,independent_projection=True,scores=scores.tolist(),
        unsupported="BAM/VCF unavailable on Windows. No such inputs used.",
        seconds=time.monotonic()-start)
    (ROOT/"output/trackA_a23_cnvkit.json").write_text(json.dumps(output,indent=2)+"\n")
    print(output)


if __name__=="__main__":
    fixture(Path(sys.argv[1]))
