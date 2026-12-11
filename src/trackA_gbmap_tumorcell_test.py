"""Track A: hypoxia program in neoplastic cells, core vs periphery, GBmap Wu2020 + Yu2020 (Darmanis excluded).
Protocol: paper/trackA_gbmap_tumorcell_prereg_LOCKED_2026-12-10.md. One run; refuses to overwrite."""
from __future__ import annotations
import hashlib, json, sys
from pathlib import Path
import h5py
import numpy as np
from scipy.stats import binomtest
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
F = ROOT / "data" / "external" / "gbmap" / "core_gbmap.h5ad"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_gbmap_tumorcell" / "result.json"
ELIG = ["YCM", "S1", "S3", "S6", "S12"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def col(o, k):
    g = o[k]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]], dtype=object)
        return cats[g["codes"][:]]
    v = g[:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object) if v.dtype.kind in "SO" else v


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    proxy = json.loads(PROXY.read_text())["genes"]
    import trackA_region_transfer as T
    sigs = T.load_sigs()
    allg = list(dict.fromkeys(proxy + [g for s in sigs.values() for g, _ in s] + ["MKI67", "TOP2A"]))
    with h5py.File(F, "r") as h:
        o = h["obs"]
        sec, au, don, l1, l3 = (col(o, k) for k in ("sector", "author", "donor_id", "annotation_level_1", "annotation_level_3"))
        use_raw = "raw" in h
        Xg = h["raw"]["X"] if use_raw else h["X"]
        var = h["raw"]["var"] if use_raw else h["var"]
        names = col(var, "feature_name") if "feature_name" in var else col(var, "_index")
        rows = np.where((sec != "unknown") & (l1 == "Neoplastic") & (au != "Darmanis2017"))[0]
        want = {g: i for i, g in enumerate(allg)}
        colmap = np.full(len(names), -1)
        for j, n in enumerate(names):
            if n in want and not (colmap == want[n]).any():
                colmap[j] = want[n]
        indptr = Xg["indptr"][:]
        E = np.zeros((len(rows), len(allg)), np.float32); tot = np.zeros(len(rows)); is_int = True
        for k, r in enumerate(rows):
            d = Xg["data"][indptr[r]:indptr[r + 1]]; ix = Xg["indices"][indptr[r]:indptr[r + 1]]
            tot[k] = d.sum()
            if is_int and np.any(d != np.round(d)):
                is_int = False
            cm = colmap[ix]; m = cm >= 0; E[k, cm[m]] = d[m]
    L = np.log2(E / np.maximum(tot, 1)[:, None] * 1e4 + 1) if is_int else E
    found = set(names)
    gi = {g: i for i, g in enumerate(allg)}
    y_all = (sec[rows] == "Core").astype(int); d_all = don[rows]
    res = {"raw_used": bool(use_raw), "integer_counts": bool(is_int), "hypoxia_genes_found": sum(g in found for g in proxy),
           "patients": {}}
    per, scores = {}, {}
    for p in sorted(set(d_all)):
        m = d_all == p
        Z = L[m]; Z = (Z - Z.mean(0)) / np.where(Z.std(0) == 0, 1, Z.std(0))
        y = y_all[m]
        hyp = Z[:, [gi[g] for g in proxy if g in found]].mean(1)
        oth = {k: -np.mean([Z[:, gi[g]] * d for g, d in sg if g in found], axis=0) for k, sg in sigs.items()}
        cc = [gi[g] for g in ("MKI67", "TOP2A") if g in found]
        oth["cell_cycle"] = Z[:, cc].mean(1) if cc else np.zeros(m.sum())
        info = {"author": str(au[rows][m][0]), "n_core": int(y.sum()), "n_periph": int((1 - y).sum())}
        if 0 < y.sum() < len(y):
            info["hypoxia_auc"] = float(roc_auc_score(y, hyp))
            info.update({f"{k}_auc": float(roc_auc_score(y, v)) for k, v in oth.items()})
            mes = l3[rows][m] == "MES-like"
            info["mes_like_frac_core"] = float(mes[y == 1].mean()); info["mes_like_frac_periph"] = float(mes[y == 0].mean())
        res["patients"][p] = info; scores[p] = (y, hyp, oth)
    aucs = [res["patients"][p]["hypoxia_auc"] for p in ELIG]
    n_pos = sum(a > 0.5 for a in aucs)
    sign_p = float(binomtest(n_pos, len(ELIG), 0.5, alternative="greater").pvalue)

    def strat(key):
        num = den = 0.0
        for p in ELIG:
            y, hyp, oth = scores[p]; s = hyp if key == "hypoxia" else oth[key]
            w = y.sum() * (1 - y).sum(); num += w * roc_auc_score(y, s); den += w
        return float(num / den)

    res["primary"] = {"eligible": ELIG, "n_pos": n_pos, "sign_test_p": sign_p, "stratified_auc": strat("hypoxia")}
    for k in list(next(iter(scores.values()))[2]):
        res[f"{k}_stratified_auc"] = strat(k)
    res["verdict"] = "PASS" if (sign_p < 0.05 and res["primary"]["stratified_auc"] >= 0.60) else "FAIL"
    res["input_sha256"] = {F.name: sha(F)}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True); OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
