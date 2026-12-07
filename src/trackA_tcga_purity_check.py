"""Track A: does the frozen 50-gene density proxy (and the edge/core signatures) track DNA-based tumor purity?
TCGA-GBM primary tumours with Xena HiSeqV2 RNA and PanCancer ABSOLUTE purity.
Protocol: paper/trackA_tcga_purity_prereg_LOCKED_2026-12-06.md. One run; refuses to overwrite.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "trackA_tcga_purity"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_tcga_purity" / "result.json"
SEED = 20261206


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def zrows(M):
    sd = M.std(1, keepdims=True)
    return (M - M.mean(1, keepdims=True)) / np.where(sd == 0, 1, sd)


def boot_rho(x, y, rng, n=10000):
    v = []
    for _ in range(n):
        i = rng.integers(0, len(x), len(x))
        v.append(spearmanr(x[i], y[i]).statistic)
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT)
        return 1
    ab = {r["array"][:15]: float(r["purity"]) for r in csv.DictReader(open(D / "absolute.txt"), delimiter="\t")
          if r["call status"] == "called" and r["purity"] not in ("", "NA")}
    with gzip.open(D / "GBM_HiSeqV2.gz", "rt") as fh:
        ids = fh.readline().rstrip("\n").split("\t")[1:]
        genes, rows = [], []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            genes.append(f[0])
            rows.append([float(x) for x in f[1:]])
    X = np.array(rows)
    keep = [j for j, i in enumerate(ids) if i[13:15] == "01" and i[:15] in ab]
    X = X[:, keep]
    pur = np.array([ab[ids[j][:15]] for j in keep])
    expressed = (X > 1).mean(1) >= 0.2
    genes = [g for g, e in zip(genes, expressed) if e]
    Z = zrows(X[expressed])
    gi = {g: i for i, g in enumerate(genes)}
    import trackA_region_transfer as T
    sigs = T.load_sigs()
    proxy = json.loads(PROXY.read_text())["genes"]
    rng = np.random.Generator(np.random.PCG64DXSM(SEED))
    res = {"n_tumours": int(len(pur)), "purity_median": float(np.median(pur)),
           "purity_iqr": [float(np.percentile(pur, 25)), float(np.percentile(pur, 75))]}
    pidx = [gi[g] for g in proxy if g in gi]
    s = Z[pidx].mean(0)
    r = spearmanr(s, pur)
    res["density_proxy"] = {"n_genes": len(pidx), "rho": float(r.statistic), "p": float(r.pvalue), "ci95": boot_rho(s, pur, rng)}
    for k, sg in sigs.items():
        use = [(gi[g], d) for g, d in sg if g in gi]
        sc = -np.mean([Z[i] * d for i, d in use], axis=0)       # higher = more "core"
        r = spearmanr(sc, pur)
        res[k] = {"n_genes": len(use), "rho_core_score_vs_purity": float(r.statistic), "p": float(r.pvalue),
                  "ci95": boot_rho(sc, pur, rng)}
    dp = res["density_proxy"]
    res["H1_proxy_tracks_purity"] = bool(dp["rho"] >= 0.4 and dp["ci95"][0] > 0)
    res["H2_signatures_track_purity"] = {k: bool(res[k]["ci95"][0] > 0) for k in sigs}
    res["verdict"] = "SUPPORTED" if res["H1_proxy_tracks_purity"] else "NOT SUPPORTED"
    res["input_sha256"] = {p.name: sha(p) for p in [D / "absolute.txt", D / "GBM_HiSeqV2.gz", PROXY]}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
