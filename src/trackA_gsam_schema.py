"""G-SAM feasibility only. Never parse CNV data rows or patient outcomes."""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import json
import math
import shlex
import sys
import zipfile
import requests

OUT = Path(__file__).resolve().parents[1]/"output/trackA_gsam_schema_2026-12-18.json"
REV = "5b2d5bf42349f3f12b66b710c37cd585a946e6a8"
URL = f"https://raw.githubusercontent.com/yhoogstrate/gsam/{REV}/ega/Submit%20sequence%20reads%20and%20experiments.tsv"
START, END = 21967750, 21995300  # GRCh37 Ensembl ENSG00000147889, BED half-open


def intervals(path):
    spans = []
    for line in path.read_text().splitlines():
        fields = line.split()
        if fields and fields[0] in ("chr9","9"):
            lo, hi = max(START,int(fields[1])), min(END,int(fields[2]))
            if lo < hi:
                spans.append((lo,hi))
    return spans


def coverage(spans):
    present = set()
    for lo,hi in spans:
        present.update(range(lo,hi))
    gaps = set(range(START, END))-present
    return dict(intervals=len(spans), union_bp=len(present), uncovered_bp=len(gaps),
                longest_gap_bp=max((k-i for i in gaps if i-1 not in gaps
                    for k in [next((j for j in range(i,END) if j in present),END)]),default=0))


def audit(folder):
    with zipfile.ZipFile(folder/"Archive (3).zip") as z:
        files = [i for i in z.infolist() if i.filename.endswith(".cns")]
        keys = set()
        for item in files:
            with z.open(item) as f:
                header = f.readline(256).decode().strip().split("\t")
            if header != "chromosome start end gene log2 depth probes weight".split():
                raise ValueError("Unexpected header")
            keys.add(Path(item.filename).stem.removesuffix("__tumour"))
        rows = [shlex.split(s) for s in z.read("identifiers.txt").decode().splitlines()]
    if rows[0]!=["pid","donor_ID","PD_ID"] or len(keys)!=len(files):
        raise ValueError("Unexpected mapping")
    matches = [(pid,donor,pd) for _,pid,donor,pd in rows[1:] if pd in keys]
    if Counter(m[2] for m in matches)!=Counter(keys) or not all(
            donor in (pid+'1',pid+'2') for pid,donor,_ in matches):
        raise ValueError("Ambiguous mapping")
    res = requests.get(URL,timeout=35)
    res.raise_for_status()
    rna = list(csv.DictReader(res.text.splitlines(), delimiter="\t"))
    runs = Counter(r["sample_alias"] for r in rna if r["library_strategy"]=="RNA-seq")
    groups = {}
    for suffix in ("1","2"):
        group = [d for p,d,k in matches if d.endswith(suffix)]
        distinct = set(group)
        groups["R"+suffix] = dict(segments_files=len(group),distinct_donor_aliases=len(distinct),
            with_RNA_alias=len(distinct & runs.keys()), multiple_DNA_files=sum(n>1 for n in Counter(group).values()),
            multiple_RNA_runs=sum(runs[d]>1 for d in distinct),
            single_file_single_run=sum(n==1 and runs[d]==1 for d,n in Counter(group).items()))
    target, background = [intervals(folder/f"S3013002_Covered.{part}.bed") for part in ("target","antitarget")]
    examples = [dict(purity=p,tumor_copies=c,log2=math.log2((2*(1-p)+p*c)/2))
                for p,c in ((.25,0),(.50,1))]
    if examples[0]["log2"] != examples[1]["log2"]:
        raise ValueError("Mixture check failed")
    return dict(scope="Headers, ID mapping, BED geometry and public submission metadata only. No segment values.",
        cns_files=len(files),columns=header, absolute_cn_field=False, distinct_pid=len(set(p for p,d,k in matches)),
        public_RNA_manifest=URL,public_sha256=hashlib.sha256(res.content).hexdigest(),
        public_runs=sum(runs.values()),public_aliases=len(runs),literal_new_in_public_alias=sum("-new" in k for k in runs),
        candidate_resections=groups, eligible_primary_patients=None,
        limits="Alias overlap is an upper bound. No verified -new map, block match, primary eligibility or absolute endpoint.",
        grch37_bed=[START,END],gene_bp=END-START,target=coverage(target),background=coverage(background),
        combined_design=coverage(target+background), purity_counterexample_artificial=examples)


if __name__=="__main__":
    data=audit(Path(sys.argv[1]))
    OUT.write_text(json.dumps(data,indent=2)+"\n")
    print(json.loads(OUT.read_text()))
