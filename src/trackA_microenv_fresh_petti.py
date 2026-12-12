"""MERIT fresh test #2: Petti et al. GSE318564 scRNA, 3 IDH-wt core/edge pairs.
Prereg: paper/trackA_microenv_petti_prereg_LOCKED_2026-12-11.md. Refuses to overwrite output.
Model, typer, CNV rule and comparators are the frozen ones from src/trackA_microenv_fresh.py.
Neftel MES-(NPC+OPC) is computed here on the same pairs' CNV-called malignant cells (position-test code path).
"""
from __future__ import annotations
import gzip, hashlib, json, sys
from pathlib import Path
import numpy as np
import scipy.io, scipy.sparse as sp
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import trackA_microenv_model as M
import trackA_microenv_data as MD
import trackA_microenv_loco as ML
import trackA_position_data as PD
import trackA_position_loco as PL
import trackA_position_sigs as S
import trackA_position_fresh_gse273274 as G

OUT = ROOT / "output" / "trackA_microenv" / "fresh_petti.json"
DX = ROOT / "data" / "external" / "petti_gse318564"
PAIRS = {"WU-1225": ("GSM9497642_WU-1225-core", "GSM9497643_WU-1225-edge"),
         "WU-1226": ("GSM9497644_WU-1226-coreCD45neg", "GSM9497645_WU-1226-edgeCD45neg"),
         "GBM034": ("GSM9497646_GBM034_Core", "GSM9497647_GBM034_Edge")}


def read10x(d):
    sub = next(p for p in (DX / d).iterdir() if p.is_dir())
    with gzip.open(sub / "features.tsv.gz", "rt") as fh:
        feats = [l.rstrip("\n").split("\t") for l in fh]
    with gzip.open(sub / "matrix.mtx.gz", "rb") as fh:
        X = sp.csr_matrix(scipy.io.mmread(fh))
    ge = np.array([len(f) < 3 or f[2] == "Gene Expression" for f in feats])
    return [f[1] for f, k in zip(feats, ge) if k], sp.csc_matrix(X[ge])


def load_pair(core, edge):
    (n1, X1), (n0, X0) = read10x(core), read10x(edge)
    assert n1 == n0
    y = np.r_[np.ones(X1.shape[1], int), np.zeros(X0.shape[1], int)]
    names, X = PD.dedup(n1, sp.hstack([X1, X0]).tocsc())
    ok = np.asarray(X.sum(0)).ravel() >= 500
    return names, X[:, ok], y[ok]


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    genes, pats = ML.load()
    sigs = S.load_benchmarks()
    model = M.train(pats, sorted(pats), genes, np.random.default_rng(M.SEED))
    pgenes, _ = PL.load()
    pgi = {g: i for i, g in enumerate(pgenes)}
    nef = [(pgi[g], w) for g, w in sigs["neftel_MES_minus_NPC_OPC"] if g in pgi]
    nidx = np.array([i for i, _ in nef]); nw = np.array([w for _, w in nef], np.float32)
    chm = PD.chrom_map()
    res = {"C": model["C"], "patients": {}}
    for pid, (core, edge) in PAIRS.items():
        names, X, y = load_pair(core, edge)
        mal = PD.cnv_malignant(X, names, chm)
        rec = {"n_malignant": [int(mal[y == 1].sum()), int(mal[y == 0].sum())],
               "n_core": int(y[~mal].sum()), "n_edge": int((1 - y[~mal]).sum()), "cd45neg_sorted": pid == "WU-1226"}
        if rec["n_core"] >= MD.MIN_SIDE and rec["n_edge"] >= MD.MIN_SIDE:
            L, nf = MD.lognorm(names, X[:, ~mal], genes)
            rec.update(M.score_patient(model, M.prep(L, y[~mal], genes), genes, sigs), genes_found=nf, eligible=True)
        else:
            rec["eligible"] = False
        rec["neftel_tumor"] = None
        if min(rec["n_malignant"]) >= PD.MIN_SIDE:
            Z, _ = G.zscore(names, X[:, mal], pgenes)
            rec["neftel_tumor"] = float(roc_auc_score(y[mal], Z[:, nidx] @ nw / len(nw)))
        res["patients"][pid] = rec
        print(pid, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in rec.items() if not isinstance(b, list) or a == "n_malignant"}, flush=True)
    prim = [r for r in res["patients"].values() if r["eligible"]]
    meth = ["MERIT", "comp_only", "state_only", "neuron_oligo_frac", "mac_minus_mg_myeloid", "mac_minus_mg_all", "ivy_ct_vs_le"]
    res["n_primary"] = len(prim)
    res["primary_mean_auc"] = {m: float(np.nanmean([r[m] for r in prim])) for m in meth}
    res["primary_n_gt_0.5"] = {m: int(sum(r[m] > 0.5 for r in prim)) for m in meth}
    wn = [r for r in prim if r["neftel_tumor"] is not None]
    res["vs_neftel"] = {"n": len(wn), "MERIT_mean": float(np.mean([r["MERIT"] for r in wn])) if wn else None,
                        "neftel_mean": float(np.mean([r["neftel_tumor"] for r in wn])) if wn else None,
                        "n_MERIT_gt_neftel": int(sum(r["MERIT"] > r["neftel_tumor"] for r in wn))}
    best = max(meth[3:], key=lambda m: np.nan_to_num(res["primary_mean_auc"][m], nan=-1))
    res["best_baseline"] = best
    res["verdict_replicates"] = bool(len(prim) >= 2 and res["primary_n_gt_0.5"]["MERIT"] == len(prim))
    res["verdict_beats_neftel"] = bool(len(wn) >= 2 and res["vs_neftel"]["n_MERIT_gt_neftel"] == len(wn))
    res["verdict_beats_best_baseline"] = bool(res["primary_mean_auc"]["MERIT"] > res["primary_mean_auc"][best])
    res["code_sha256"] = {f: hashlib.sha256((ROOT / "src" / f).read_bytes()).hexdigest()
                          for f in ("trackA_microenv_fresh_petti.py", "trackA_microenv_model.py")}
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "patients"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
