"""A23 discovery-only STAR counts. No user-supplied file IDs or study switching."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5, sha256
from pathlib import Path
import json
import sys
import time

import numpy as np
import pandas as pd
import requests

from trackA_a23_manifest import MANIFEST, ROOT, require

LOCK = "6e5310961b0db49d361c1e695f0d54adc043279f7cce9e27746e75358c1b89b3"
CORE = "CDKN2A CDKN2B MTAP PTPRC AIF1 LST1 RBFOX3 SNAP25 SYT1".split()
TARGET = "ENSG00000147889"


def roster():
    data = MANIFEST.read_bytes()
    require(sha256(data).hexdigest() == LOCK, "File manifest drift")
    return json.loads(data)["cohorts"]["discovery"]["files"]


def verified(path, spec):
    return path.is_file() and path.stat().st_size == spec["bytes"] and md5(path.read_bytes()).hexdigest() == spec["md5"]


def download(path, spec):
    if verified(path, spec):
        return path
    for attempt in range(6):
        try:
            r = requests.get("https://api.gdc.cancer.gov/data/"+spec["uuid"], timeout=(12,120))
            r.raise_for_status()
            if len(r.content) == spec["bytes"] and md5(r.content).hexdigest() == spec["md5"]:
                path.write_bytes(r.content)
                return path
        except requests.RequestException:
            if attempt == 5:
                raise
        time.sleep(2**attempt)
    raise ValueError("GDC file failed integrity check")


def fetch_rna(cache):
    folder = cache/"star"
    folder.mkdir(exist_ok=True, parents=True)
    rows = roster()
    def one(row):
        spec = row["rna"]
        return download(folder/spec["uuid"], spec)
    with ThreadPoolExecutor(4) as pool:
        for n,_ in enumerate(pool.map(one, rows), 1):
            if n % 10 == 0 or n == len(rows):
                print(n, "verified", flush=True)


def parse_star(path):
    with path.open(encoding="utf-8") as stream:
        tag = stream.readline().strip()
    frame = pd.read_csv(path, sep="\t", comment="#", usecols=[
        "gene_id","gene_name","gene_type","unstranded","tpm_unstranded"])
    frame = frame.loc[frame.gene_id.str.startswith("ENSG")].copy()
    # PAR_Y aliases are separate pseudoautosomal rows. Drop ambiguous stable IDs.
    frame.index = frame.gene_id.str.split(".", regex=False).str[0]
    frame = frame.loc[~frame.index.duplicated(keep=False)]
    if TARGET in frame.index:
        require(frame.loc[TARGET,"gene_name"] == "CDKN2A", "Gene identity mismatch")
    return frame,tag


def matrix(cache):
    rows = roster()
    genes = None
    rna, counts, tags = [], [], []
    for row in rows:
        spec = row["rna"]
        path = cache/"star"/spec["uuid"]
        require(verified(path,spec), "Invalid cache")
        frame,tag = parse_star(path)
        meta = frame[["gene_name","gene_type"]]
        if genes is None:
            genes = meta
        require(genes.equals(meta), "Inconsistent STAR schema")
        rna.append(frame.tpm_unstranded.to_numpy(float))
        counts.append(frame.unstranded.to_numpy(float))
        tags.append(tag)
    return genes, np.stack(rna), np.stack(counts), tags


if __name__ == "__main__":
    cache = Path(sys.argv[1])
    fetch_rna(cache)
    g,x,c,t = matrix(cache)
    print(x.shape, sorted(set(t)), np.min(x.sum(1)), np.max(x.sum(1)))
