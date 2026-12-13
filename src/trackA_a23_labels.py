"""Same-specimen DNA endpoint and eligibility. Discovery-only entry point."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal,InvalidOperation
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from trackA_a23_rna import ROOT,TARGET,require,roster,verified,download
from trackA_a23_cache import load
from trackA_a23_coverage import qc

MTAP="ENSG00000099810"
COORD={TARGET:("CDKN2A","chr9","21967752","21995301"),MTAP:("MTAP","chr9","21802636","21937651")}
HEADER="gene_id gene_name chromosome start end copy_number min_copy_number max_copy_number".split()


def call(rows,gid):
    if not rows:
        return "absent"
    if len(rows)>1:
        return "duplicate"
    row=rows[0]
    require(len(row)==8 and tuple(row[1:5])==COORD[gid],"Gene annotation mismatch")
    if any(v.strip().lower() in {"","na","nan","n/a",".","null","--"} for v in row[5:]):
        return "uncovered"
    try:
        fields=[Decimal(v) for v in row[5:]]
    except InvalidOperation:
        return "invalid"
    if not all(v.is_finite() and v>=0 and v==v.to_integral_value() for v in fields):
        return "invalid"
    middle,lo,hi=fields
    if not lo<=middle<=hi:
        return "inconsistent"
    if hi==0:
        return "zero"
    if lo==0:
        return "mixed"
    if lo==hi==1:
        return "one"
    if lo==hi==2:
        return "two"
    return "retained"


def decode(path):
    data={TARGET:[],MTAP:[]}
    with path.open("rt",encoding="utf-8") as stream:
        require(stream.readline().strip().split("\t")==HEADER,"Unexpected DNA header")
        for line in stream:
            if not line.startswith((TARGET,MTAP)):
                continue
            fields=line.rstrip("\r\n").split("\t")
            gid=fields[0].split(".")[0]
            if gid in data:
                data[gid].append(fields)
    return tuple(call(data[g],g) for g in (TARGET,MTAP))


def assay(paths,good_rna):
    require(len(paths)==len(good_rna),"Length mismatch")
    status=np.array([decode(p) for p in paths])
    dna,mtap=status.T
    eligible=np.isin(dna,["one","two","retained","zero"]) & good_rna
    ix=np.flatnonzero(eligible)
    y=(dna[ix]=="zero").astype(int)
    groups={"single_copy":dna[ix]=="one","two_copy":dna[ix]=="two",
            "zero_mtap_retained":(y==1)&np.isin(mtap[ix],["one","two","retained"]),
            "zero_mtap_missing_or_ambiguous":(y==1)&~np.isin(mtap[ix],["one","two","retained","zero"])}
    report=dict(matched=len(paths),eligible=len(ix),positive=int(y.sum()),negative=int(len(y)-y.sum()),
        rna_qc_failed=int((~good_rna).sum()),dna_dispositions=dict(Counter(dna.tolist())),
        excluded=int((~eligible).sum()),subgroups={k:int(v.sum()) for k,v in groups.items()},
        endpoint="AscatNGS GRCh38 CDKN2A gene row. Whole gene min=median=max=0.")
    return ix,y,groups,report


def discovery(cache,fetch=False):
    rows=roster()
    d=cache/"dna-dev"
    d.mkdir(exist_ok=True)
    def one(row):
        spec=row["dna"]
        path=d/spec["uuid"]
        if fetch:
            download(path,spec)
        require(verified(path,spec),"Missing or unverified discovery DNA")
        return path
    with ThreadPoolExecutor(4) as pool:
        paths=list(pool.map(one,rows))
    genes,_,x,c=load(cache)
    ix,y,groups,report=assay(paths,qc(genes,x,c))
    report.update(discovery_floor=bool(len(y)>=60 and min(np.bincount(y,minlength=2))>=15),
                  label_digest=sha256(np.column_stack((ix,y)).astype("<i8").tobytes()).hexdigest(),
                  preregistration="732303b",confirmatory_assays_accessed=False)
    return ix,y,groups,report


def fixture():
    cases={"0 0 0":"zero","0 0 1":"mixed","1 0 1":"mixed","1 1 1":"one","2 2 2":"two",
           "2 1 3":"retained","1 2 2":"inconsistent","2 1 1":"inconsistent","NA 0 0":"uncovered",
           "-1 -1 -1":"invalid","0.1 0 1":"invalid","3.0 3 3":"retained","bad 0 0":"invalid"}
    assert call([],TARGET)=="absent"
    for values,expected in cases.items():
        row=[TARGET,*COORD[TARGET],*values.split()]
        assert call([row],TARGET)==expected and call([row,row],TARGET)=="duplicate"
    return len(cases)


if __name__=="__main__":
    checks=fixture()
    _,_,_,report=discovery(Path(sys.argv[1]),True)
    report["fixture_patterns"]=checks
    print(report)
    (ROOT/"output/trackA_a23_discovery_qc.json").write_text(json.dumps(report,indent=2)+"\n")
