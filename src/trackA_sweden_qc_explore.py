"""EXPLORATORY QC (not pre-registered, no verdict): is the Sweden tumor-cell result driven by cell quality?
Checks per patient: UMI count of core vs periphery tumor cells; hypoxia AUROC within UMI-matched strata (quintiles);
hypoxia AUROC per sample replicate pair. Reuses the frozen loader of src/trackA_sweden_5ala_test.py."""
from __future__ import annotations
import json, sys
from pathlib import Path
import h5py
import numpy as np
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import trackA_sweden_5ala_test as S  # noqa: E402

OUT = ROOT / "output" / "trackA_sweden_qc_explore" / "result.json"


def main():
    proxy = json.loads(S.PROXY.read_text())["genes"]
    res = {}
    for pid, core_z in (("SL040", {"High"}), ("SL057", {"Bulk"})):
        f = S.D / f"{pid}.h5ad"
        zone, loc, E, _, found = S.load(f, proxy)
        with h5py.File(f, "r") as h:
            o = h["obs"]
            ct = S.col(o, "CellType"); umi = S.col(o, "total_UMIs").astype(float)[ct == "Tumor"]
            mito = S.col(o, "MitoFraction").astype(float)[ct == "Tumor"]
        n_loc = {l: int((loc == l).sum()) for l in set(loc)}
        core = np.array([z in core_z for z in zone]) & np.array([n_loc[l] >= 20 for l in loc])
        edge = (zone == "Periphery") & (loc != "Cortex") & np.array([n_loc[l] >= 20 for l in loc])
        keep = core | edge
        Z = S.zscore(E[keep]); y = core[keep].astype(int)
        hyp = Z[:, [i for i, g in enumerate(proxy) if g in found]].mean(1)
        u, m = umi[keep], mito[keep]
        q = np.quantile(u, [0.2, 0.4, 0.6, 0.8]); b = np.digitize(u, q)
        strata = []
        for k in range(5):
            mk = b == k
            if 0 < y[mk].sum() < mk.sum() and (1 - y[mk]).sum() >= 10:
                strata.append((k, int(y[mk].sum()), int((1 - y[mk]).sum()), float(roc_auc_score(y[mk], hyp[mk]))))
        res[pid] = {"umi_median_core": float(np.median(u[y == 1])), "umi_median_edge": float(np.median(u[y == 0])),
                    "mito_median_core": float(np.median(m[y == 1])), "mito_median_edge": float(np.median(m[y == 0])),
                    "umi_auc_core_vs_edge": float(roc_auc_score(y, u)),
                    "hypoxia_auc_by_umi_quintile": strata,
                    "hypoxia_vs_umi_spearman": float(__import__("scipy.stats").stats.spearmanr(hyp, u).statistic)}
    OUT.parent.mkdir(parents=True, exist_ok=True); OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
