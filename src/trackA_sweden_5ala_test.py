"""Track A: hypoxia program in tumor cells only, 5-ALA high/bulk vs periphery, CELLxGENE SL040 + SL057.
Protocol: paper/trackA_sweden_5ala_prereg_LOCKED_2026-12-10.md. One run; refuses to overwrite."""
from __future__ import annotations
import hashlib, itertools, json, sys
from pathlib import Path
import h5py
import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "cxg_sweden"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_sweden_5ala" / "result.json"
MIN_CELLS = 20
RANK = {"Necrotic core": 3, "High": 2, "Low": 1, "Periphery": 0}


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


def load(f, genes):
    """Return obs fields and a dense (cells x genes) log-expression matrix for tumor cells and requested genes."""
    with h5py.File(f, "r") as h:
        o = h["obs"]
        ct, zone, loc = col(o, "CellType"), col(o, "Zone"), col(o, "Location")
        tot = col(o, "total_UMIs").astype(float)
        names = col(h["var"], "feature_name")
        want = {g: i for i, g in enumerate(genes)}
        colmap = np.full(len(names), -1)
        for j, n in enumerate(names):
            if n in want and colmap[colmap == want[n]].size == 0:
                colmap[j] = want[n]
        rows = np.where(ct == "Tumor")[0]
        X = h["X"]; indptr = X["indptr"][:]
        out = np.zeros((len(rows), len(genes)), np.float32)
        is_int = True
        for a in range(0, len(rows), 4000):
            rr = rows[a:a + 4000]
            lo, hi = indptr[rr[0]], indptr[rr[-1] + 1]
            dat = X["data"][lo:hi]; ind = X["indices"][lo:hi]
            if is_int and np.any(dat != np.round(dat)):
                is_int = False
            for k, r in enumerate(rr):
                s, e = indptr[r] - lo, indptr[r + 1] - lo
                cm = colmap[ind[s:e]]; m = cm >= 0
                out[a + k, cm[m]] = dat[s:e][m]
    if is_int:
        out = np.log2(out / tot[rows][:, None] * 1e4 + 1)
    return zone[rows], loc[rows], out, is_int, [g for g in genes if g in set(names)]


def zscore(M):
    return (M - M.mean(0)) / np.where(M.std(0) == 0, 1, M.std(0))


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    proxy = json.loads(PROXY.read_text())["genes"]
    import trackA_region_transfer as T
    sigs = T.load_sigs()
    allg = list(dict.fromkeys(proxy + [g for s in sigs.values() for g, _ in s] + ["MKI67", "TOP2A"]))
    res, strata = {"patients": {}}, []
    for pid, core_z in (("SL040", {"High"}), ("SL057", {"Bulk"})):
        zone, loc, E, is_int, found = load(D / f"{pid}.h5ad", allg)
        locs = sorted(set(loc))
        n_loc = {l: int((loc == l).sum()) for l in locs}
        core_locs = [l for l in locs if set(zone[loc == l]) <= core_z and n_loc[l] >= MIN_CELLS]
        edge_locs = [l for l in locs if set(zone[loc == l]) == {"Periphery"} and l != "Cortex" and n_loc[l] >= MIN_CELLS]
        keep = np.isin(loc, core_locs + edge_locs)
        Zk = zscore(E[keep]); gi = {g: i for i, g in enumerate(allg)}
        present = [g for g in proxy if g in found]
        hyp = Zk[:, [gi[g] for g in present]].mean(1)
        y = np.isin(loc[keep], core_locs).astype(int)
        others = {}
        for k, sg in sigs.items():
            u = [(gi[g], d) for g, d in sg if g in found]
            others[k] = -np.mean([Zk[:, i] * d for i, d in u], axis=0)
        cc = [gi[g] for g in ("MKI67", "TOP2A") if g in found]
        others["cell_cycle"] = Zk[:, cc].mean(1) if cc else np.zeros(len(y))
        strata.append((pid, hyp, y, loc[keep], core_locs, edge_locs, others))
        info = {"x_integer_counts": bool(is_int), "hypoxia_genes_found": len(present), "core_locations": core_locs,
                "edge_locations": edge_locs, "n_core_cells": int(y.sum()), "n_edge_cells": int((1 - y).sum()),
                "hypoxia_auc": float(roc_auc_score(y, hyp))}
        info.update({f"{k}_auc": float(roc_auc_score(y, v)) for k, v in others.items()})
        if pid == "SL040":
            Zall = zscore(E); hall = Zall[:, [gi[g] for g in present]].mean(1)
            pts = [(l, RANK[zone[loc == l][0]], float(hall[loc == l].mean())) for l in locs
                   if n_loc[l] >= MIN_CELLS and l != "Cortex"]
            info["gradient_locations"] = pts
            info["gradient_spearman_rho"] = float(spearmanr([p[1] for p in pts], [p[2] for p in pts]).statistic)
        res["patients"][pid] = info

    def stat(assign):
        num = den = 0.0
        for (pid, hyp, y, lc, cl, el, _), core in zip(strata, assign):
            yy = np.isin(lc, core).astype(int)
            w = yy.sum() * (1 - yy).sum(); num += w * roc_auc_score(yy, hyp); den += w
        return num / den

    obs = stat([s[4] for s in strata])
    spaces = [list(itertools.combinations(s[4] + s[5], len(s[4]))) for s in strata]
    vals = [stat([list(c) for c in combo]) for combo in itertools.product(*spaces)]
    p = float(np.mean([v >= obs - 1e-12 for v in vals]))
    res["primary"] = {"stratified_auc": float(obs), "location_perm_p": p, "n_assignments": len(vals)}
    for k in list(strata[0][6]):
        num = den = 0.0
        for pid, hyp, y, *_ , oth in strata:
            w = y.sum() * (1 - y).sum(); num += w * roc_auc_score(y, oth[k]); den += w
        res[f"{k}_stratified_auc"] = float(num / den)
    res["verdict"] = "PASS" if (obs >= 0.60 and p < 0.05) else "FAIL"
    res["input_sha256"] = {f"{x}.h5ad": sha(D / f"{x}.h5ad") for x in ("SL040", "SL057")}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True); OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
