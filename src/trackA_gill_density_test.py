"""Track A: is MRI core vs edge expression explained by tumor-cell content? Locked test on Gill et al. 2014 (GSE59612).

Protocol: paper/trackA_gill_density_prereg_LOCKED_2026-12-06.md. One run; refuses to overwrite.
Labels: contrast-enhancing (CE, core = 1) vs non-enhancing FLAIR+ (NE, edge = 0). Normal brain samples are
used only to build the tumor-content score (no region label is used to build any score).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "trackA_gill_gse59612"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_gill_density" / "result.json"
N_BOOT = 10000
N_TUMOR_GENES = 100
SEED = 20261206


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(name):
    with gzip.open(D / f"GSE59612_{name}_FPKM.txt.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")[1:]
        g, rows = [], []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            try:
                vals = [float(x) if x not in ("", "NA") else np.nan for x in f[1:]]
            except ValueError:
                continue                     # malformed row (gene name containing a tab, e.g. TRAV14/DV4)
            g.append(f[0])
            rows.append(vals)
    return g, hdr, np.log2(np.array(rows) + 1)


def merge(parts):
    common = set(parts[0][0])
    for p in parts[1:]:
        common &= set(p[0])
    cnt = {}
    for g in parts[0][0]:
        cnt[g] = cnt.get(g, 0) + 1
    genes = sorted(g for g in common if cnt.get(g) == 1 and all(p[0].count(g) == 1 for p in parts[:1]))
    mats = []
    for gl, _h, m in parts:
        idx = {g: i for i, g in enumerate(gl)}
        mats.append(m[[idx[g] for g in genes]])
    return genes, mats


def zrows(M):
    sd = M.std(1, keepdims=True)
    return (M - M.mean(1, keepdims=True)) / np.where(sd == 0, 1, sd)


def score(Z, genes, sig):
    gi = {g: i for i, g in enumerate(genes)}
    use = [(gi[g], d) for g, d in sig if g in gi]
    return -np.mean([Z[i] * d for i, d in use], axis=0), len(use)   # higher = more core


def resid(s, c):
    A = np.column_stack([np.ones(len(c)), c])
    return s - A @ np.linalg.lstsq(A, s, rcond=None)[0]


def boot_ci(s, y, rng):
    i1, i0 = np.where(y == 1)[0], np.where(y == 0)[0]
    v = [roc_auc_score(np.r_[np.ones(len(i1)), np.zeros(len(i0))],
                       np.r_[s[rng.choice(i1, len(i1))], s[rng.choice(i0, len(i0))]]) for _ in range(N_BOOT)]
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def analyse(genes, CE, NE, NB, sigs, proxy, rng):
    X = np.hstack([CE, NE])
    y = np.r_[np.ones(CE.shape[1]), np.zeros(NE.shape[1])].astype(int)
    keep = (X > 1).mean(1) >= 0.2
    genes = [g for g, k in zip(genes, keep) if k]
    X, NB = X[keep], NB[keep]
    Z = zrows(X)
    # tumor-content scores built without region labels
    gi = {g: i for i, g in enumerate(genes)}
    pidx = [gi[g] for g in proxy if g in gi]
    dens_proxy = Z[pidx].mean(0)
    tumor_minus_normal = X.mean(1) - NB.mean(1)                    # tumor (all samples) vs normal brain
    tg = np.argsort(-tumor_minus_normal, kind="stable")[:N_TUMOR_GENES]
    dens_tn = Z[tg].mean(0)
    res = {"n_core": int(y.sum()), "n_edge": int((1 - y).sum()), "n_genes": len(genes),
           "n_proxy_genes_found": len(pidx)}
    for nm, c in (("density_proxy_gbmspace50", dens_proxy), ("density_tumor_vs_normal100", dens_tn)):
        res[nm] = {"auc": float(roc_auc_score(y, c)), "ci95": boot_ci(c, y, rng)}
    for k, sg in sigs.items():
        raw, n = score(Z, genes, sg)
        adj = resid(raw, dens_tn)
        adj_p = resid(raw, dens_proxy)
        res[k] = {"n_genes": n,
                  "raw_auc": float(roc_auc_score(y, raw)), "raw_ci95": boot_ci(raw, y, rng),
                  "adj_tn_auc": float(roc_auc_score(y, adj)), "adj_tn_ci95": boot_ci(adj, y, rng),
                  "adj_proxy_auc": float(roc_auc_score(y, adj_p))}
    d = res["density_tumor_vs_normal100"]
    h1 = d["ci95"][0] > 0.5 and d["auc"] >= 0.80
    h2 = all(abs(res[k]["adj_tn_auc"] - 0.5) < abs(res[k]["raw_auc"] - 0.5) for k in sigs)
    h3 = all(res[k]["adj_tn_ci95"][0] <= 0.5 <= res[k]["adj_tn_ci95"][1] for k in sigs)
    res["H1_density_separates"] = bool(h1)
    res["H2_adjustment_moves_toward_chance"] = bool(h2)
    res["H3_no_signal_left"] = bool(h3)
    res["verdict"] = "SUPPORTED" if (h1 and h2) else "NOT SUPPORTED"
    return res


def load_sigs():
    import trackA_region_transfer as T
    return T.load_sigs()


def selftest():
    rng = np.random.default_rng(0)
    G = 600
    genes = [f"G{i}" for i in range(G)]
    dens = np.r_[rng.uniform(0.5, 1, 40), rng.uniform(0, 0.5, 36)]
    base = rng.normal(size=(G, 76))
    base[:50] += 3 * dens                                      # tumor genes follow density
    X = np.exp2(base + 5) - 1
    NB = np.exp2(rng.normal(size=(G, 17)) + 5) - 1
    sigs = {"a": [(f"G{i}", 1) for i in range(10)], "b": [(f"G{i}", -1) for i in range(10, 20)]}
    r = analyse(genes, X[:, :40], X[:, 40:], NB, sigs, [f"G{i}" for i in range(20, 50)], np.random.default_rng(1))
    print(json.dumps({k: r[k] for k in ("density_tumor_vs_normal100", "verdict")}), r["a"]["raw_auc"], r["a"]["adj_tn_auc"])
    assert r["verdict"] == "SUPPORTED"
    print("selftest ok")


def main():
    if "--selftest" in sys.argv:
        global N_BOOT
        N_BOOT = 300
        return selftest()
    if OUT.exists():
        print("refusing to overwrite", OUT)
        return 1
    parts = [read("contrast-enhancing_glioma"), read("non-enhancing_glioma"), read("non-neoplastic_brain")]
    genes, (CE, NE, NB) = merge(parts)
    proxy = json.loads(PROXY.read_text())["genes"]
    res = analyse(genes, CE, NE, NB, load_sigs(), proxy, np.random.Generator(np.random.PCG64DXSM(SEED)))
    res["input_sha256"] = {p.name: sha(p) for p in sorted(D.glob("*FPKM*.gz"))}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
