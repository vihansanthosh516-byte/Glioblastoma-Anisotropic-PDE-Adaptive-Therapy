"""A23 necessary condition. Count even ambiguous loci before filtering."""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz"
SHA = "81359865bab048361cbeaf91c9441aac4c700b63978e6691d579d78bf2322d30"


def audit(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Wrong GENCODE release or corrupt archive")
    genes = []
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if not line.startswith("chr9\t"):
                continue
            _, _, kind, start, end, _, _, _, attrs = line.split("\t")
            if kind != "gene":
                continue
            fields = dict(re.findall(r'(gene_id|gene_type|gene_name) "([^"]+)"', attrs))
            genes.append(dict(fields, midpoint=(int(start)+int(end))/2))
    target, = [g for g in genes if g["gene_id"].split(".")[0] == "ENSG00000147889"]
    assert target["gene_name"] == "CDKN2A"
    windows = {}
    for side, sign in (("left", -1), ("right", 1)):
        hits = [g for g in genes if 750000 <= sign*(g["midpoint"]-target["midpoint"]) <= 2000000]
        coding = [g["gene_name"] for g in hits if g["gene_type"] == "protein_coding"]
        windows[side] = dict(all_loci=hits, coding=coding, upper_bound=len(coding))
    possible = min(w["upper_bound"] for w in windows.values()) >= 5
    return dict(source=URL, sha256=SHA, build="GRCh38 chr9", target=target, windows=windows,
                required_each_side=5, before_uniqueness_and_detection=True,
                structurally_possible=possible, eligible_upper_bound=None if possible else 0,
                patient_data_read=False)


if __name__ == "__main__":
    result = audit(Path(sys.argv[1]))
    (ROOT/"output/trackA_a23_geometry.json").write_text(json.dumps(result, indent=2)+"\n")
