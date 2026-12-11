"""Track A: hypoxia program inside malignant nuclei only (CNV 7+/10- call), core vs margin, Greenwald GSE237183 Visium spots.
Protocol: paper/trackA_greenwald_tumorspot_prereg_LOCKED_2026-12-10.md. One run; refuses to overwrite."""
from __future__ import annotations
import gzip, hashlib, json, re, sys
from pathlib import Path
import numpy as np
import scipy.io, scipy.sparse as sp
from sklearn.metrics import roc_auc_score
from sklearn.mixture import GaussianMixture

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "gse237183"
GPL = ROOT / "data" / "external" / "gse116520" / "GPL10558.annot.gz"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_greenwald_tumorspot" / "result.json"
PAT = {"ZH881": ("zh881t1", "zh881inf"), "ZH916": ("zh916t1", "zh916inf"), "ZH1019": ("zh1019t1", "zh1019inf")}
N_PERM, SEED = 10000, 202612103


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def chrom_map():
    m = {}
    with gzip.open(GPL, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = None
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if hdr is None:
                if l.startswith("ID\t"):
                    hdr = f; si, ci = f.index("Gene symbol"), f.index("Chromosome annotation")
                continue
            if len(f) > ci and f[si] and "///" not in f[si]:
                r = re.match(r"Chromosome (\w+),", f[ci])
                if r:
                    m[f[si]] = r.group(1)
    return m


def load(pre):
    import h5py
    f = next(D.glob(f"GSM*_{pre}_filtered_feature_bc_matrix.h5"))
    with h5py.File(f, "r") as h:
        m = h["matrix"]
        X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:]))
        names = [x.decode() for x in m["features"]["name"][:]]
    return names, X


def strat_auc(s, y, pat, pats):
    num = den = 0.0
    for p in pats:
        m = pat == p; w = y[m].sum() * (1 - y[m]).sum()
        num += w * roc_auc_score(y[m], s[m]); den += w
    return num / den


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    chm = chrom_map()
    proxy = json.loads(PROXY.read_text())["genes"]
    import trackA_region_transfer as T
    sigs = T.load_sigs()
    S_h, S_b, S_c, Y, P, info = [], [], [], [], [], {}
    for pid, (cpre, mpre) in PAT.items():
        nc, Xc = load(cpre); nm, Xm = load(mpre)
        assert nc == nm
        X = sp.hstack([Xc, Xm]).tocsc()
        y = np.r_[np.ones(Xc.shape[1], int), np.zeros(Xm.shape[1], int)]
        lib = np.asarray(X.sum(0)).ravel(); ok = lib >= 500
        X, y, lib = X[:, ok], y[ok], lib[ok]
        # collapse duplicate symbols by keeping first occurrence
        seen, rows, names = set(), [], []
        for i, n in enumerate(nc):
            if n not in seen:
                seen.add(n); rows.append(i); names.append(n)
        X = X[rows]
        det = np.asarray((X > 0).mean(1)).ravel() >= 0.10
        Xd = X[det].toarray().astype(np.float32); gn = [n for n, k in zip(names, det) if k]
        L = np.log2(Xd / lib[None, :] * 1e4 + 1)
        Z = (L - L.mean(1, keepdims=True)) / np.where(L.std(1, keepdims=True) == 0, 1, L.std(1, keepdims=True))
        c7 = [i for i, g in enumerate(gn) if chm.get(g) == "7"]; c10 = [i for i, g in enumerate(gn) if chm.get(g) == "10"]
        cnv = Z[c7].mean(0) - Z[c10].mean(0)
        gm = GaussianMixture(2, random_state=0).fit(cnv[:, None])
        hi = int(np.argmax(gm.means_.ravel())); sep = float(abs(np.diff(gm.means_.ravel())[0]))
        post = gm.predict_proba(cnv[:, None])[:, hi]; mal = post >= 0.95
        info[pid] = {"nuclei": int(len(y)), "chr7_genes": len(c7), "chr10_genes": len(c10), "mixture_sep": sep,
                     "malignant_frac_core": float(mal[y == 1].mean()), "malignant_frac_margin": float(mal[y == 0].mean()),
                     "n_mal_core": int(mal[y == 1].sum()), "n_mal_margin": int(mal[y == 0].sum())}
        if sep < 0.1:
            info[pid]["excluded"] = "no 7+/10- separation"; continue
        gi = {g: i for i, g in enumerate(gn)}
        Lm = L[:, mal]
        Zm = (Lm - Lm.mean(1, keepdims=True)) / np.where(Lm.std(1, keepdims=True) == 0, 1, Lm.std(1, keepdims=True))
        S_h.append(Zm[[gi[g] for g in proxy if g in gi]].mean(0))
        bs = [(gi[g], d) for g, d in sigs["bastola"] if g in gi]
        S_b.append(-np.mean([Zm[i] * d for i, d in bs], axis=0))
        S_c.append(Zm[[gi[g] for g in ("MKI67", "TOP2A") if g in gi]].mean(0) if any(g in gi for g in ("MKI67", "TOP2A")) else np.zeros(mal.sum()))
        Y.append(y[mal]); P.append(np.array([pid] * int(mal.sum())))
        info[pid]["hypoxia_auc"] = float(roc_auc_score(y[mal], S_h[-1])) if 0 < y[mal].sum() < mal.sum() else None
    h, b, c, y, pat = map(np.concatenate, (S_h, S_b, S_c, Y, P))
    elig = [p for p in info if "excluded" not in info[p] and info[p]["n_mal_core"] >= 20 and info[p]["n_mal_margin"] >= 20]
    em = np.isin(pat, elig)
    obs = strat_auc(h[em], y[em], pat[em], elig)
    rng = np.random.Generator(np.random.PCG64DXSM(SEED)); ye = y[em]; pe = pat[em]
    groups = [np.where(pe == p)[0] for p in elig]; cnt = 0
    for _ in range(N_PERM):
        yy = ye.copy()
        for g in groups:
            yy[g] = yy[rng.permutation(g)]
        cnt += strat_auc(h[em], yy, pe, elig) >= obs - 1e-12
    pval = (1 + cnt) / (1 + N_PERM)
    res = {"patients": info, "eligible": elig, "primary": {"stratified_auc": float(obs), "perm_p": pval},
           "bastola_stratified_auc": float(strat_auc(b[em], y[em], pe, elig)),
           "cell_cycle_stratified_auc": float(strat_auc(c[em], y[em], pe, elig))}
    allpos = all(info[p]["hypoxia_auc"] > 0.5 for p in elig)
    res["verdict"] = "PASS" if (len(elig) > 0 and obs >= 0.60 and pval < 0.05 and allpos) else "FAIL"
    res["input_sha256"] = {f.name: sha(f) for v in PAT.values() for x in v for f in D.glob(f"GSM*_{x}_filtered_feature_bc_matrix.h5")}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True); OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
