"""Track A: does the hypoxia/MES program mark MRI-enhancing core beyond DNA-measured purity? Hu et al. 2023.

Protocol: paper/trackA_hu_purity_prereg_LOCKED_2026-12-06.md. One run; refuses to overwrite.
Data: Synapse syn52256644 counts.txt (raw counts, Ensembl IDs) + Supplementary Data 1 "2 Case Assay"
(CE/NE label, diagnosis, IDH, WES-inferred tumor purity per sample).
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "hu2023"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_hu_purity" / "result.json"
N_PERM = 10000
SEED = 20261207


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def case_assay():
    import openpyxl
    r = list(openpyxl.load_workbook(D / "MOESM5.xlsx", read_only=True)["2 Case Assay"].iter_rows(values_only=True))
    h = r[0]
    return [dict(zip(h, x)) for x in r[1:] if x[0]]


def resid(s, c):
    A = np.column_stack([np.ones(len(c)), c])
    return s - A @ np.linalg.lstsq(A, s, rcond=None)[0]


def perm_p(s, y, pat, rng):
    """One-sided p: shuffle CE/NE labels within patient (patients with one label type stay fixed)."""
    obs = roc_auc_score(y, s)
    groups = [np.where(pat == p)[0] for p in np.unique(pat)]
    cnt = 0
    for _ in range(N_PERM):
        yy = y.copy()
        for g in groups:
            yy[g] = yy[rng.permutation(g)]
        if roc_auc_score(yy, s) >= obs - 1e-12:
            cnt += 1
    return float(obs), (1 + cnt) / (1 + N_PERM)


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT)
        return 1
    rows = case_assay()
    elig = [x for x in rows if x["Diagnosis"] == "GBM" and str(x["IDH mutation status"]).lower().startswith("w")
            and x["MRI contrast enhancing annotation"] in ("CE", "NE") and str(x["RNAseq"]).lower() == "yes"
            and isinstance(x["Tumor purity (WES inferred)"], (int, float))]
    sym = json.loads((D / "ensg_to_symbol.json").read_text())
    with open(D / "counts.txt") as fh:
        hdr = [c.strip('"') for c in fh.readline().rstrip("\n").split("\t")]
        col = {c: j for j, c in enumerate(hdr)}
        use = [x for x in elig if str(x["Sample ID"]) in col]
        idx = [col[str(x["Sample ID"])] for x in use]
        agg = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            g = sym.get(f[0].strip('"').split(".")[0])
            if not g:
                continue
            v = np.array([float(f[j]) for j in idx])
            agg[g] = agg[g] + v if g in agg else v
    genes = list(agg)
    C = np.array([agg[g] for g in genes])
    L = np.log2(C / C.sum(0) * 1e6 + 1)
    keep = (L > 1).mean(1) >= 0.2
    genes = [g for g, k in zip(genes, keep) if k]
    L = L[keep]
    Z = (L - L.mean(1, keepdims=True)) / np.where(L.std(1, keepdims=True) == 0, 1, L.std(1, keepdims=True))
    gi = {g: i for i, g in enumerate(genes)}
    y = np.array([1 if x["MRI contrast enhancing annotation"] == "CE" else 0 for x in use])
    pat = np.array([str(x["Patient ID"]) for x in use])
    wes = np.array([float(x["Tumor purity (WES inferred)"]) for x in use])
    rng = np.random.Generator(np.random.PCG64DXSM(SEED))
    proxy = json.loads(PROXY.read_text())["genes"]
    hyp = Z[[gi[g] for g in proxy if g in gi]].mean(0)
    import trackA_purity_model as PM
    rna_pur, n_model = PM.predict({g: L[i] for i, g in enumerate(genes)})
    res = {"n": int(len(y)), "n_ce": int(y.sum()), "n_ne": int((1 - y).sum()), "n_patients": int(len(set(pat))),
           "n_patients_both": int(sum(len(set(y[pat == p])) == 2 for p in set(pat))),
           "wes_purity_ce_median": float(np.median(wes[y == 1])), "wes_purity_ne_median": float(np.median(wes[y == 0])),
           "wes_purity_auc": float(roc_auc_score(y, wes)),
           "rna_purity_model_vs_wes_rho": float(spearmanr(rna_pur, wes).statistic), "rna_model_genes": n_model,
           "hypoxia_vs_wes_rho": float(spearmanr(hyp, wes).statistic)}
    a, p = perm_p(hyp, y, pat, rng)
    res["hypoxia_raw"] = {"auc": a, "perm_p": p}
    a, p = perm_p(resid(hyp, wes), y, pat, rng)
    res["hypoxia_adj_wes"] = {"auc": a, "perm_p": p}
    res["hypoxia_adj_rna_purity_auc"] = float(roc_auc_score(y, resid(hyp, rna_pur)))
    import trackA_region_transfer as T
    for k, sg in T.load_sigs().items():
        u = [(gi[g], d) for g, d in sg if g in gi]
        sc = -np.mean([Z[i] * d for i, d in u], axis=0)
        res[k] = {"raw_auc": float(roc_auc_score(y, sc)), "adj_wes_auc": float(roc_auc_score(y, resid(sc, wes)))}
    h = res["hypoxia_adj_wes"]
    res["verdict"] = "REPLICATED" if (h["auc"] >= 0.70 and h["perm_p"] < 0.05) else "NOT REPLICATED"
    res["input_sha256"] = {n: sha(D / n) for n in ("counts.txt", "MOESM5.xlsx", "ensg_to_symbol.json")}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
