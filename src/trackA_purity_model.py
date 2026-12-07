"""Track A: RNA-based tumor purity model trained on TCGA-GBM DNA (ABSOLUTE) purity, then applied to
region-labelled cohorts. --freeze fits and saves the model; --gill runs the locked Gill test.
Protocol: paper/trackA_purity_gill_prereg_LOCKED_2026-12-06.md.
"""
from __future__ import annotations
import csv, gzip, hashlib, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
TC = ROOT / "data" / "external" / "trackA_tcga_purity"
MODEL = ROOT / "output" / "trackA_purity_model" / "purity_model.json"
OUT = ROOT / "output" / "trackA_purity_model" / "gill_result.json"
SEED = 20261206


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def freeze():
    ab = {r["array"][:15]: float(r["purity"]) for r in csv.DictReader(open(TC / "absolute.txt"), delimiter="\t")
          if r["call status"] == "called" and r["purity"] not in ("", "NA")}
    fh = gzip.open(TC / "GBM_HiSeqV2.gz", "rt")
    ids = fh.readline().rstrip("\n").split("\t")[1:]
    g, R = [], []
    for l in fh:
        f = l.rstrip("\n").split("\t"); g.append(f[0]); R.append([float(x) for x in f[1:]])
    X = np.array(R)
    keep = [j for j, i in enumerate(ids) if i[13:15] == "01" and i[:15] in ab]
    X = X[:, keep]; y = np.array([ab[ids[j][:15]] for j in keep])
    e = (X > 1).mean(1) >= 0.2
    X = X[e]; g = [a for a, b in zip(g, e) if b]
    v = np.argsort(-X.var(1), kind="stable")[:3000]
    # within-sample rank transform makes the model portable across platforms (RSEM vs FPKM)
    Rk = np.apply_along_axis(lambda c: (np.argsort(np.argsort(c)) + 1) / len(c), 0, X)
    A = Rk[v].T
    mu, sd = A.mean(0), A.std(0); sd[sd == 0] = 1
    m = RidgeCV(alphas=np.logspace(-1, 5, 13)).fit((A - mu) / sd, y)
    MODEL.write_text(json.dumps({"genes": [g[i] for i in v], "all_genes_for_rank": g, "mu": mu.tolist(), "sd": sd.tolist(),
                                 "coef": m.coef_.tolist(), "intercept": float(m.intercept_), "alpha": float(m.alpha_),
                                 "n_train": int(len(y)), "note": "within-sample rank over expressed TCGA genes"}))
    print("frozen", len(v), "genes alpha", m.alpha_)


def predict(expr_by_gene):
    M = json.loads(MODEL.read_text())
    allg = [x for x in M["all_genes_for_rank"] if x in expr_by_gene]
    E = np.array([expr_by_gene[x] for x in allg])
    Rk = np.apply_along_axis(lambda c: (np.argsort(np.argsort(c)) + 1) / len(c), 0, E)
    gi = {x: i for i, x in enumerate(allg)}
    cols = []
    for k, x in enumerate(M["genes"]):
        cols.append(Rk[gi[x]] if x in gi else np.full(E.shape[1], M["mu"][k]))
    A = np.array(cols).T
    return ((A - np.array(M["mu"])) / np.array(M["sd"])) @ np.array(M["coef"]) + M["intercept"], len([x for x in M["genes"] if x in gi])


def boot(s, y, rng, n=10000):
    i1, i0 = np.where(y == 1)[0], np.where(y == 0)[0]
    v = [roc_auc_score(np.r_[np.ones(len(i1)), np.zeros(len(i0))], np.r_[s[rng.choice(i1, len(i1))], s[rng.choice(i0, len(i0))]]) for _ in range(n)]
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def gill():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    import trackA_gill_density_test as G
    import trackA_region_transfer as T
    parts = [G.read("contrast-enhancing_glioma"), G.read("non-enhancing_glioma")]
    genes, (CE, NE) = G.merge(parts + [G.read("non-neoplastic_brain")])[0], G.merge(parts + [G.read("non-neoplastic_brain")])[1][:2]
    X = np.hstack([CE, NE]); y = np.r_[np.ones(CE.shape[1]), np.zeros(NE.shape[1])].astype(int)
    pur, n_used = predict({g: X[i] for i, g in enumerate(genes)})
    rng = np.random.Generator(np.random.PCG64DXSM(SEED))
    res = {"n_core": int(y.sum()), "n_edge": int((1 - y).sum()), "model_genes_found": n_used,
           "pred_purity_core_median": float(np.median(pur[y == 1])), "pred_purity_edge_median": float(np.median(pur[y == 0])),
           "purity_auc": float(roc_auc_score(y, pur)), "purity_ci95": boot(pur, y, rng)}
    Z = G.zrows(X)
    proxy = json.loads((ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json").read_text())["genes"]
    gi = {g: i for i, g in enumerate(genes)}
    hyp = Z[[gi[g] for g in proxy if g in gi]].mean(0)
    res["hypoxia_program_auc"] = float(roc_auc_score(y, hyp))
    res["hypoxia_adj_purity_auc"] = float(roc_auc_score(y, G.resid(hyp, pur)))
    res["hypoxia_vs_purity_rho"] = float(spearmanr(hyp, pur).statistic)
    for k, sg in T.load_sigs().items():
        raw, _ = G.score(Z, genes, sg)
        res[k] = {"raw_auc": float(roc_auc_score(y, raw)), "adj_purity_auc": float(roc_auc_score(y, G.resid(raw, pur))),
                  "adj_purity_ci95": boot(G.resid(raw, pur), y, rng)}
    res["H1_purity_separates"] = bool(res["purity_ci95"][0] > 0.5 and res["purity_auc"] >= 0.75)
    res["H2_hypoxia_survives_purity"] = bool(res["hypoxia_adj_purity_auc"] >= 0.70)
    res["code_sha256"] = sha(__file__); res["model_sha256"] = sha(MODEL)
    OUT.write_text(json.dumps(res, indent=2)); print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    if "--freeze" in sys.argv: freeze()
    elif "--gill" in sys.argv: sys.exit(gill())


def ivy():
    out = ROOT / "output" / "trackA_purity_model" / "ivy_result.json"
    if out.exists():
        print("refusing to overwrite", out); return 1
    import pandas as pd
    import trackA_region_transfer as T
    I = ROOT / "data" / "external" / "ivygap"
    genes_df = pd.read_csv(I / "matrix" / "rows-genes.csv")
    fpkm = pd.read_csv(I / "matrix" / "fpkm_table.csv", index_col=0)
    fpkm.columns = fpkm.columns.astype(int)
    det = pd.read_csv(I / "rna_seq_samples_details.csv")
    det = det[det.structure_acronym.isin(["CT-reference-histology", "IT-reference-histology", "LE-reference-histology"])]
    det = det[det.sample_id.isin(fpkm.columns)]
    x = np.log2(fpkm[det.sample_id.tolist()] + 1)
    x.index = genes_df.set_index("gene_id").loc[x.index, "gene_symbol"].values
    x = x.groupby(level=0).mean()
    genes = list(x.index); X = x.values
    zone = det.structure_acronym.str[:2].values; donors = det.donor_id.values
    pur, n_used = predict({g: X[i] for i, g in enumerate(genes)})
    keep = (X > 1).mean(1) >= 0.2
    Z = X[keep]; gk = [g for g, k in zip(genes, keep) if k]
    Z = (Z - Z.mean(1, keepdims=True)) / np.where(Z.std(1, keepdims=True) == 0, 1, Z.std(1, keepdims=True))
    gi = {g: i for i, g in enumerate(gk)}
    proxy = json.loads((ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json").read_text())["genes"]
    hyp = Z[[gi[g] for g in proxy if g in gi]].mean(0)
    def resid(s, c):
        A = np.column_stack([np.ones(len(c)), c]); return s - A @ np.linalg.lstsq(A, s, rcond=None)[0]
    def donor_perm_p(s, y, d, rng, n=10000):
        obs = roc_auc_score(y, s); cnt = 0
        grp = [np.where(d == k)[0] for k in np.unique(d)]
        for _ in range(n):
            yy = y.copy()
            for g in grp: yy[g] = yy[rng.permutation(g)]
            if len(set(yy)) == 2 and roc_auc_score(yy, s) >= obs - 1e-12: cnt += 1
        return (1 + cnt) / (1 + n)
    rng = np.random.Generator(np.random.PCG64DXSM(SEED))
    res = {"model_genes_found": n_used, "n_donors": int(len(np.unique(donors)))}
    for contrast in ("LE", "IT"):
        m = (zone == "CT") | (zone == contrast)
        y = (zone[m] == "CT").astype(int); d = donors[m]
        adj = resid(hyp[m], pur[m])
        res[f"CT_vs_{contrast}"] = {"n_ct": int(y.sum()), "n_other": int((1 - y).sum()), "n_donors": int(len(np.unique(d))),
            "purity_auc": float(roc_auc_score(y, pur[m])), "hypoxia_auc": float(roc_auc_score(y, hyp[m])),
            "hypoxia_adj_purity_auc": float(roc_auc_score(y, adj)), "hypoxia_adj_perm_p": donor_perm_p(adj, y, d, rng)}
    b = res["CT_vs_LE"]
    res["verdict"] = "REPLICATED" if (b["hypoxia_adj_purity_auc"] >= 0.70 and b["hypoxia_adj_perm_p"] < 0.05) else "NOT REPLICATED"
    res["code_sha256"] = sha(__file__); res["model_sha256"] = sha(MODEL)
    out.write_text(json.dumps(res, indent=2)); print(json.dumps(res, indent=2)); return 0


if __name__ == "__main__" and "--ivy" in sys.argv:
    sys.exit(ivy())
