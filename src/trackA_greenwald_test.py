"""Track A: hypoxia program, enhancing vs infiltrating Visium sections, Greenwald GSE237183.
Protocol: paper/trackA_greenwald_prereg_LOCKED_2026-12-09.md. One run; refuses to overwrite."""
from __future__ import annotations
import hashlib, itertools, json, sys
from pathlib import Path
import h5py
import numpy as np
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "gse237183"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_greenwald" / "result.json"
SECS = [("zh881t1", "ZH881", 1), ("zh916t1", "ZH916", 1), ("zh1019t1", "ZH1019", 1),
        ("zh881inf", "ZH881", 0), ("zh916inf", "ZH916", 0), ("zh1007inf", "ZH1007", 0), ("zh1019inf", "ZH1019", 0)]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def resid(s, c):
    A = np.column_stack([np.ones(len(c)), c])
    return s - A @ np.linalg.lstsq(A, s, rcond=None)[0]


def pseudobulk(f):
    with h5py.File(f, "r") as h:
        m = h["matrix"]
        data, ind = m["data"][:], m["indices"][:]
        ng = int(m["shape"][0])
        names = [x.decode() for x in m["features"]["name"][:]]
    tot = np.bincount(ind, weights=data, minlength=ng)
    agg = {}
    for n, v in zip(names, tot):
        agg[n] = agg.get(n, 0.0) + v
    return agg


def exact_p(s, y):
    obs = roc_auc_score(y, s)
    n, k = len(y), int(y.sum())
    hits = tot = 0
    for c in itertools.combinations(range(n), k):
        yy = np.zeros(n, int); yy[list(c)] = 1
        tot += 1; hits += roc_auc_score(yy, s) >= obs - 1e-12
    return float(obs), hits / tot


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    files = {s: next(D.glob(f"GSM*_{s}_filtered_feature_bc_matrix.h5")) for s, _, _ in SECS}
    pbs = [pseudobulk(files[s]) for s, _, _ in SECS]
    genes = sorted(set.intersection(*[set(p) for p in pbs]))
    C = np.array([[p[g] for p in pbs] for g in genes])
    L = np.log2(C / C.sum(0) * 1e6 + 1)
    keep = (L > 1).sum(1) >= 3
    genes = [g for g, k in zip(genes, keep) if k]; L = L[keep]
    Z = (L - L.mean(1, keepdims=True)) / np.where(L.std(1, keepdims=True) == 0, 1, L.std(1, keepdims=True))
    gi = {g: i for i, g in enumerate(genes)}
    y = np.array([lab for _, _, lab in SECS]); pat = [p for _, p, _ in SECS]
    used = [g for g in json.loads(PROXY.read_text())["genes"] if g in gi]
    hyp = Z[[gi[g] for g in used]].mean(0)
    import trackA_purity_model as PM
    pur, n_model = PM.predict({g: L[i] for i, g in enumerate(genes)}); pur = np.asarray(pur)
    r = resid(hyp, pur)
    res = {"sections": [s for s, _, _ in SECS], "y": y.tolist(), "hypoxia_genes_used": len(used),
           "purity_model_genes": n_model, "purity": pur.round(4).tolist(),
           "purity_auc": float(roc_auc_score(y, pur))}
    a, p = exact_p(hyp, y); res["hypoxia_raw"] = {"auc": a, "exact_p": p}
    a, p = exact_p(r, y); res["hypoxia_adj_purity"] = {"auc": a, "exact_p": p}
    pairs = {}
    for P in ("ZH881", "ZH916", "ZH1019"):
        c = [i for i in range(7) if pat[i] == P and y[i] == 1][0]; e = [i for i in range(7) if pat[i] == P and y[i] == 0][0]
        pairs[P] = {"raw_diff": float(hyp[c] - hyp[e]), "adj_diff": float(r[c] - r[e])}
    res["paired"] = pairs
    import trackA_region_transfer as T
    for k, sg in T.load_sigs().items():
        u = [(gi[g], d) for g, d in sg if g in gi]
        sc = -np.mean([Z[i] * d for i, d in u], axis=0)
        res[k] = {"raw_auc": float(roc_auc_score(y, sc)), "adj_purity_auc": float(roc_auc_score(y, resid(sc, pur)))}
    h = res["hypoxia_adj_purity"]
    res["verdict"] = "PASS" if (h["auc"] >= 0.70 and h["exact_p"] < 0.05) else "FAIL"
    res["input_sha256"] = {f.name: sha(f) for f in files.values()}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
