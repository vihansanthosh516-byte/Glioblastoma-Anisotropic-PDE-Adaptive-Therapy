"""Discovery-only measurement feasibility, never DNA labels."""
from collections import Counter
from pathlib import Path
import gzip
import json
import re
import sys

import numpy as np
import pandas as pd

from trackA_a23_geometry import audit
from trackA_a23_rna import ROOT, CORE, TARGET, matrix, require, roster

MIN_TRAIN = 32


def positions(path):
    require(not audit(path)["structurally_possible"], "Wrong A23 geometry")
    rows = []
    with gzip.open(path,"rt") as stream:
        for line in stream:
            if not line.startswith("chr"):
                continue
            chrom, _, feature, a, b, _, _, _, attrs = line.split("\t")
            if feature != "gene":
                continue
            f = dict(re.findall(r'(gene_id|gene_type|gene_name) "([^"]+)"', attrs))
            rows.append((f["gene_id"].split(".")[0],f["gene_name"],f["gene_type"],
                         chrom, (int(a)+int(b))/2))
    table = pd.DataFrame(rows,columns=["id","symbol","biotype","chr","mid"])
    return table.loc[~table.id.duplicated(False) & ~table.symbol.duplicated(False)].set_index("id")


def align(genes, gtf):
    pos = positions(gtf).reindex(genes.index)
    require(pos.loc[TARGET, "symbol"] == "CDKN2A", "Missing target")
    pos["distance"] = pos.mid - pos.loc[TARGET,"mid"]
    pos["unique_coding"] = ((pos.biotype == "protein_coding") & (genes.gene_type=="protein_coding")
                            & (pos.symbol == genes.gene_name))
    return pos


def qc(genes, x, counts):
    core = []
    for symbol in CORE:
        idx, = np.flatnonzero(genes.gene_name.to_numpy()==symbol)
        core.append(idx)
    require(genes.index[core[0]]==TARGET, "Stable ID mismatch")
    valid = (np.isfinite(x).all(1) & (x>=0).all(1) & (np.abs(x.sum(1)-1e6)<1e4)
             & np.isfinite(counts).all(1) & (counts>=0).all(1)
             & (np.floor(counts)==counts).all(1) & (counts.sum(1)>0))
    return valid


def main(cache):
    genes,x,counts,tags = matrix(cache)
    pos = align(genes,cache/"genes.gz")
    require(set(tags) == {"# gene-model: GENCODE v36"}, "Annotation mismatch")
    valid = qc(genes,x,counts)
    require(valid.sum()>=60, "Insufficient usable discovery RNA")
    missing = (x[valid] <= 0).sum(0)
    windows = {}
    for limit in [2,3,4,5,6,7,8,9,10,11,12,13,14,15]:
        windows[limit]={}
        for sign,key in [(-1,"left"),(1,"right")]:
            mask = (pos.unique_coding & (pos.chr=="chr9") &
                    (sign*pos.distance).between(750000,limit*1000000)).to_numpy()
            safe = mask & (missing <= MIN_TRAIN//5)
            ordered = pos[safe].sort_values("distance",key=abs)
            windows[limit][key] = dict(available=int(mask.sum()),
                detected_80pct=int((mask & (missing<=valid.sum()//5)).sum()),
                guaranteed=int(safe.sum()), nearest_guaranteed=ordered.symbol.tolist()[:10])
    symbols = set(genes.gene_name[~genes.gene_name.duplicated(False)].dropna())
    cnape = json.loads((ROOT/"output/trackA_a23_fixture.json").read_text())["CNAPE"]["features"]
    seg = np.loadtxt(cache/"gene_names_in_segments.csv",dtype=str,delimiter=",")
    index = int(np.where(seg=="CDKN2A")[0].item())
    rcane = set(seg.ravel())-{"None"}
    result = dict(scope="Discovery RNA only. Zero TPM counts as a non-detection, not a missing measurement.",
        dna_opened=False,confirmatory_rna_opened=False, data_shape=list(x.shape),
        workflow_counts=Counter(f["rna"]["workflow_version"] for f in roster()),
        star_tags=Counter(tags), qc_pass=int(valid.sum()), unique_core=CORE,
        min_training_subset=MIN_TRAIN, max_non_detections_for_guarantee=MIN_TRAIN//5,
        method="If all non-detections land in a training subset, retention is still >=80%.",
        inner_bp=750000,outer_Mb=windows,
        CNAPE=dict(published_union=len(cnape),unambiguous=len(set(cnape)&symbols),missing=sorted(set(cnape)-symbols)),
        RCANE=dict(symbols=len(rcane),unambiguous=len(rcane&symbols),
                   local_segment=index, local_matched=sorted(set(seg[index])&symbols)))
    print("eligible",result["qc_pass"],result["CNAPE"],result["RCANE"])
    print({k:[(z["detected_80pct"],z["guaranteed"]) for z in v.values()] for k,v in windows.items()})
    (ROOT/"output/trackA_a23_coverage.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]))
