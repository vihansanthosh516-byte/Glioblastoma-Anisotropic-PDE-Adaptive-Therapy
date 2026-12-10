"""Track A: hypoxia program, core vs margin snRNA pseudobulk, Pai GSE286419.
Protocol: paper/trackA_pai_prereg_LOCKED_2026-12-09.md. One run; refuses to overwrite."""
from __future__ import annotations
import gzip, hashlib, itertools, json, sys
from pathlib import Path
import numpy as np
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "gse286419"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_pai" / "result.json"
SAMP = [("GSM8727406_GBM1C", "P1", 1), ("GSM8727407_GBM1M", "P1", 0), ("GSM8727412_GBM4C", "P4", 1),
        ("GSM8727413_GBM4M", "P4", 0), ("GSM8727416_GBM6C", "P6", 1), ("GSM8727417_GBM6M", "P6", 0)]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def resid(s, c):
    A = np.column_stack([np.ones(len(c)), c])
    return s - A @ np.linalg.lstsq(A, s, rcond=None)[0]


def pseudobulk(pre):
    with gzip.open(D / f"{pre}_features.tsv.gz", "rt") as fh:
        names = [l.rstrip("\n").split("\t")[1] for l in fh]
    tot = np.zeros(len(names))
    with gzip.open(D / f"{pre}_matrix.mtx.gz", "rt") as fh:
        for l in fh:
            if not l.startswith("%"):
                break
        r, c, v = np.loadtxt(fh, dtype=np.float64, unpack=True)
    np.add.at(tot, r.astype(int) - 1, v)
    agg = {}
    for n, x in zip(names, tot):
        agg[n] = agg.get(n, 0.0) + x
    return agg


def exact_p(s, y):
    obs = roc_auc_score(y, s); n, k = len(y), int(y.sum()); hits = tot = 0
    for c in itertools.combinations(range(n), k):
        yy = np.zeros(n, int); yy[list(c)] = 1; tot += 1; hits += roc_auc_score(yy, s) >= obs - 1e-12
    return float(obs), hits / tot


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    pbs = [pseudobulk(p) for p, _, _ in SAMP]
    genes = sorted(set.intersection(*[set(p) for p in pbs]))
    C = np.array([[p[g] for p in pbs] for g in genes])
    L = np.log2(C / C.sum(0) * 1e6 + 1)
    keep = (L > 1).sum(1) >= 3; genes = [g for g, k in zip(genes, keep) if k]; L = L[keep]
    Z = (L - L.mean(1, keepdims=True)) / np.where(L.std(1, keepdims=True) == 0, 1, L.std(1, keepdims=True))
    gi = {g: i for i, g in enumerate(genes)}
    y = np.array([b for _, _, b in SAMP]); pat = [p for _, p, _ in SAMP]
    used = [g for g in json.loads(PROXY.read_text())["genes"] if g in gi]
    hyp = Z[[gi[g] for g in used]].mean(0)
    import trackA_purity_model as PM
    pur, n_model = PM.predict({g: L[i] for i, g in enumerate(genes)}); pur = np.asarray(pur)
    r = resid(hyp, pur)
    res = {"samples": [s for s, _, _ in SAMP], "hypoxia_genes_used": len(used), "purity_model_genes": n_model,
           "purity": pur.round(4).tolist(), "purity_auc": float(roc_auc_score(y, pur))}
    a, p = exact_p(hyp, y); res["hypoxia_raw"] = {"auc": a, "exact_p": p}
    a, p = exact_p(r, y); res["hypoxia_adj_purity"] = {"auc": a, "exact_p": p}
    res["paired"] = {P: {"raw_diff": float(hyp[2 * i] - hyp[2 * i + 1]), "adj_diff": float(r[2 * i] - r[2 * i + 1])}
                     for i, P in enumerate(["P1", "P4", "P6"])}
    n_pos = sum(v["adj_diff"] > 0 for v in res["paired"].values())
    import trackA_region_transfer as T
    for k, sg in T.load_sigs().items():
        u = [(gi[g], d) for g, d in sg if g in gi]
        sc = -np.mean([Z[i] * d for i, d in u], axis=0)
        res[k] = {"raw_auc": float(roc_auc_score(y, sc)), "adj_purity_auc": float(roc_auc_score(y, resid(sc, pur)))}
    res["verdict"] = "PASS (directional only)" if (n_pos == 3 and res["hypoxia_adj_purity"]["auc"] >= 0.70) else "FAIL"
    res["input_sha256"] = {f"{p}_matrix.mtx.gz": sha(D / f"{p}_matrix.mtx.gz") for p, _, _ in SAMP}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True); OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
