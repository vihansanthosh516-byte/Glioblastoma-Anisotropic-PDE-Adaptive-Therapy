"""Track A: hypoxia/MES program vs core beyond RNA purity in GSE116520 (core vs peritumoral).
Protocol: paper/trackA_gse116520_prereg_LOCKED_2026-12-09.md. One run; refuses to overwrite."""
from __future__ import annotations
import gzip, hashlib, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, binomtest
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "gse116520"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_gse116520" / "result.json"
N_PERM, SEED = 10000, 20261209


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def resid(s, c):
    A = np.column_stack([np.ones(len(c)), c])
    return s - A @ np.linalg.lstsq(A, s, rcond=None)[0]


def perm_p(s, y, rng):
    obs = roc_auc_score(y, s)
    cnt = sum(roc_auc_score(rng.permutation(y), s) >= obs - 1e-12 for _ in range(N_PERM))
    return float(obs), (1 + cnt) / (1 + N_PERM)


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    p2s = {}
    with gzip.open(D / "GPL10558.annot.gz", "rt", encoding="utf-8", errors="replace") as fh:
        hdr = None
        for line in fh:
            if hdr is None:
                if line.startswith("ID\t"):
                    hdr = line.rstrip("\n").split("\t"); si = hdr.index("Gene symbol")
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) > si and f[si] and "///" not in f[si]:
                p2s[f[0]] = f[si]
    titles, rows = None, {}
    with gzip.open(D / "soft.txt.gz", "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [t.strip('"') for t in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith('"ILMN'):
                f = line.rstrip("\n").split("\t")
                g = p2s.get(f[0].strip('"'))
                if g:
                    try:
                        rows.setdefault(g, []).append([float(x) for x in f[1:]])
                    except ValueError:
                        pass
    keep = [i for i, t in enumerate(titles) if not t.startswith("Control")]
    y = np.array([1 if titles[i].startswith("Tumour Core") else 0 for i in keep])
    idxn = np.array([int(titles[i].split()[-1]) for i in keep])
    genes = list(rows)
    L = np.array([np.mean(rows[g], 0)[keep] for g in genes])
    Z = (L - L.mean(1, keepdims=True)) / np.where(L.std(1, keepdims=True) == 0, 1, L.std(1, keepdims=True))
    gi = {g: i for i, g in enumerate(genes)}
    proxy = json.loads(PROXY.read_text())["genes"]
    used = [g for g in proxy if g in gi]
    hyp = Z[[gi[g] for g in used]].mean(0)
    import trackA_purity_model as PM
    pur, n_model = PM.predict({g: L[i] for i, g in enumerate(genes)})
    pur = np.asarray(pur)
    rng = np.random.Generator(np.random.PCG64DXSM(SEED))
    res = {"n": int(len(y)), "n_core": int(y.sum()), "n_pt": int((1 - y).sum()),
           "hypoxia_genes_used": len(used), "purity_model_genes": n_model,
           "purity_core_median": float(np.median(pur[y == 1])), "purity_pt_median": float(np.median(pur[y == 0])),
           "purity_auc": float(roc_auc_score(y, pur)),
           "hypoxia_vs_purity_rho": float(spearmanr(hyp, pur).statistic)}
    a, p = perm_p(hyp, y, rng); res["hypoxia_raw"] = {"auc": a, "perm_p": p}
    r = resid(hyp, pur)
    a, p = perm_p(r, y, rng); res["hypoxia_adj_purity"] = {"auc": a, "perm_p": p}
    d = [r[(y == 1) & (idxn == k)][0] - r[(y == 0) & (idxn == k)][0] for k in range(1, 18)]
    res["secondary_index_paired_sign"] = {"n_pos": int(sum(x > 0 for x in d)), "n": 17,
        "p_one_sided": float(binomtest(sum(x > 0 for x in d), 17, 0.5, alternative="greater").pvalue),
        "note": "assumes Core k pairs with PT k; GEO does not state this"}
    import trackA_region_transfer as T
    for k, sg in T.load_sigs().items():
        u = [(gi[g], dd) for g, dd in sg if g in gi]
        sc = -np.mean([Z[i] * dd for i, dd in u], axis=0)
        res[k] = {"raw_auc": float(roc_auc_score(y, sc)), "adj_purity_auc": float(roc_auc_score(y, resid(sc, pur)))}
    h = res["hypoxia_adj_purity"]
    res["verdict"] = "PASS" if (h["auc"] >= 0.70 and h["perm_p"] < 0.05) else "FAIL"
    res["input_sha256"] = {n: sha(D / n) for n in ("soft.txt.gz", "GPL10558.annot.gz")}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
