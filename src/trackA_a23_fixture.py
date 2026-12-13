"""Artificial A23 smoke tests. No study files or outcomes."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys
import time
import zipfile
import zlib

ROOT = Path(__file__).resolve().parents[1]
D = Path(sys.argv[1]).resolve()
report = {"scope": "artificial inputs only", "sha256": {}}


PINS = {
    "hg19.gz": "c7aac08e8e579051e181a8e6d11ccfa1f7bdf4ab70699c4697475e121583f29f",
    "CDKN2A_string_interactions.tsv": "a48da3768cd0cef1a8df9ebbfe30b9a6bb98f57cd05e1a72e5e2ef57e21734e1",
    "tail": "8190434a2517e89343c1de8675672a39fdab63aed401bf79dbfae93b0725aa6f",
    "RCANE/data/edge_indices.pt": "bd8b0540ceeb0706e2f9b99c0ffd7be91a29b52cebfb00d502fd9b62cb90a587",
    "gene_names_in_segments.csv": "c619b27a9688a66b031baca8830c7bc7dbfb37fd49cf8ed5f85a8f1d6390983a",
    "start_end_chr_in_segs.csv": "c6bef8bf4aad0bb5eb8cff2418fbcfeccfa5f02da290604e94a498450bdb3265",
    "model/model_architecture.py": "230d5ac412fe9412d2f6667f58dde18002ca8a29198bf1355d21c3524271bf1a",
    "model/utils_model.py": "2fe290d495be9291b3a646046dbf227342c83457575a39c9b0c55cd76319299f",
    "RCANE/model/trained_model/RCANE_mp0.25_20241017_153141_cuda.pth": "d52af96bbcdf3329d57612cb5e2dc8b9013f3bbd134bacbf8f9a44c406e644d3"
}


def read(name):
    data = (D/name).read_bytes()
    report["sha256"][name] = hashlib.sha256(data).hexdigest()
    if report["sha256"][name] != PINS[name]:
        raise ValueError(name)
    return data


def member(key, raw):
    # The last 65536 bytes hold the central directory for Zenodo 17498269.
    archive = zipfile.ZipFile(D/"tail")
    info, = [x for x in archive.infolist() if key in x.filename]
    assert raw.startswith(b"PK\x03\x04")
    start = 30 + sum(struct.unpack_from("<HH", raw, 26))
    data = zlib.decompress(raw[start:start+info.compress_size], -15)
    assert len(data) == info.file_size and zlib.crc32(data) == info.CRC
    report["sha256"][info.filename] = hashlib.sha256(data).hexdigest()
    if report["sha256"][info.filename] != PINS[info.filename]:
        raise ValueError(info.filename)
    return data


def cnape():
    t = time.monotonic()
    genes = {}
    for row in csv.DictReader(gzip.decompress(read("hg19.gz")).decode().splitlines(), delimiter="\t"):
        genes.setdefault(row["genename"], (row["chr"], int(row["start"])+int(row["end"])))
    chrom, center = genes["CDKN2A"]
    near = sorted((g for g in genes if genes[g][0] == chrom),
                  key=lambda g: abs(genes[g][1]-center))[:50]
    edges = read("CDKN2A_string_interactions.tsv").decode().splitlines()[1:]
    nodes = {g for line in edges for g in line.split("\t")[:2]}
    assert "CDKN2A" in nodes and near[0] == "CDKN2A"
    features = sorted(set(near) | nodes)
    code = """
    .libPaths(c(".",.libPaths()))
    library(glmnet)
    set.seed(20261211)
    x=matrix(rnorm(60*NFEATURE),60)
    y=rep(0:1,30)
    fit=cv.glmnet(x,y,family="binomial",alpha=.1,foldid=rep(1:3,20),type.measure="mse")
    p=predict(fit,newx=x[1:2,],s="lambda.min",type="response")
    stopifnot(all(is.finite(p)),all(p>=0),all(p<=1))
    cat(as.character(packageVersion("glmnet")))
    """.replace("NFEATURE", str(len(features)))
    version = subprocess.check_output([sys.argv[2], "--vanilla", "-"], input=code, cwd=D, text=True)
    return dict(glmnet=version.strip(), features=features, string_nodes=len(nodes),
                seconds=time.monotonic()-t, finite=True)


report["CNAPE"] = cnape()
print(report["CNAPE"]["glmnet"])
import io
import numpy as np
import torch
for name in ("model/model_architecture.py", "model/utils_model.py"):
    read(name)
sys.path.insert(0, str(D))
from model.utils_model import prepare_masking
read("tail")
edges = torch.load(io.BytesIO(member("edge_indices", (D/"edge").read_bytes())),
                   weights_only=True, map_location="cpu")
assert "GBM" in edges["positive"]
names = np.loadtxt(io.StringIO(read("gene_names_in_segments.csv").decode()), dtype=str, delimiter=",")
segments = list(csv.DictReader(read("start_end_chr_in_segs.csv").decode().splitlines()))
assert len(names) == len(segments)
idx, = [i for i,s in enumerate(segments) if s["chrom"]=="9" and
        int(s["loc.start"]) <= 21995301 and int(s["loc.end"]) >= 21967752]
assert "CDKN2A" in names[idx]
print(idx,names.shape)

t = time.monotonic()
torch.set_num_threads(2)
torch.manual_seed(20261211)
# Trusted published full module (not a state_dict). Check ZIP CRC before decoding.
model = torch.load(io.BytesIO(member("20241017", (D/"checkpoint.range").read_bytes())),
                   weights_only=False, map_location="cpu").eval()
cohort = torch.tensor([list(model.cancer_types).index("GBM")])
rna = torch.rand(1, *names.shape)
padding = torch.tensor(names == "None")
rna[:, padding] = 0
mask = prepare_masking(rna, padding, 0., "cpu")
with torch.no_grad():
    prediction = model(rna, cohort, [edges["positive"]["GBM"]],
                       [edges["negative"]["GBM"]], mask)
score = prediction[0, idx].item()
assert np.isfinite(score)
report["RCANE"] = dict(torch=torch.__version__, shape=list(names.shape),
                       segment_index_zero_based=idx, coordinates=segments[idx],
                       genes=names[idx].tolist(), artificial_output=score,
                       seconds=time.monotonic()-t)
report["blocked"] = {
    "same_input_logistic": "Insufficient right flank. See trackA_a23_geometry.json.",
    "CNVkit": "cnvlib absent from original interpreter at preflight. No common eligible cohort.",
    "CopyKAT": "copykat absent from local R libraries at preflight. No common eligible cohort."
}
(ROOT/"output/trackA_a23_fixture.json").write_text(json.dumps(report, indent=2)+"\n")
