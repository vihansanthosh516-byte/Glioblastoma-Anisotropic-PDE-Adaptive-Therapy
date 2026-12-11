"""Track A microenvironment model: leave-one-cohort-out development on training cohorts only.
Output: output/trackA_microenv/loco.json
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import trackA_microenv_model as M
import trackA_position_sigs as S

CACHE = ROOT / "output" / "trackA_microenv" / "cache.npz"
TUMOR = ROOT / "output" / "trackA_position" / "cache.npz"
OUT = ROOT / "output" / "trackA_microenv" / "loco.json"


def load():
    z = np.load(CACHE, allow_pickle=True); genes = list(z["genes"])
    pats = {}
    for k in z.files:
        if k.startswith("L|"):
            _, c, p = k.split("|")
            pats[(c, p)] = M.prep(z[k].astype(np.float32), z[f"y|{c}|{p}"].astype(int), genes)
    return genes, pats


def neftel_tumor(sig):
    z = np.load(TUMOR, allow_pickle=True); gi = {g: i for i, g in enumerate(z["genes"])}
    u = [(gi[g], w) for g, w in sig if g in gi]; idx = [i for i, _ in u]; w = np.array([w for _, w in u], np.float32)
    return {tuple(k.split("|")[1:]): M.auc(z[f"y|{'|'.join(k.split('|')[1:])}"].astype(int), z[k].astype(np.float32)[:, idx] @ w)
            for k in z.files if k.startswith("Z|")}


def main():
    genes, pats = load()
    sigs = S.load_benchmarks()
    nef = neftel_tumor(sigs["neftel_MES_minus_NPC_OPC"])
    rng = np.random.default_rng(M.SEED)
    keys = sorted(pats)
    res = {"n_patients": len(keys), "per_patient": {}, "folds": {}}
    for h in sorted({k[0] for k in keys}):
        model = M.train(pats, [k for k in keys if k[0] != h], genes, rng)
        res["folds"][h] = {"C": model["C"], "inner": model["inner"], "comp_w": dict(zip(M.TYPES, model["w"].round(3).tolist()))}
        for k in keys:
            if k[0] == h:
                r = M.score_patient(model, pats[k], genes, sigs)
                r["neftel_tumor"] = nef.get(k, float("nan"))
                res["per_patient"]["|".join(k)] = r
                print(k, {a: round(b, 3) for a, b in r.items() if isinstance(b, float)}, flush=True)
    methods = ["MERIT", "comp_only", "state_only", "neuron_oligo_frac", "mac_minus_mg_myeloid", "mac_minus_mg_all", "ivy_ct_vs_le", "neftel_tumor"]
    pp = res["per_patient"]
    res["mean_auc"] = {m: float(np.nanmean([r[m] for r in pp.values()])) for m in methods}
    res["n_gt_0.5"] = {m: int(sum(r[m] > 0.5 for r in pp.values())) for m in methods}
    both = [r for r in pp.values() if not np.isnan(r["neftel_tumor"])]
    res["paired_with_neftel"] = {"n": len(both), "MERIT_mean": float(np.mean([r["MERIT"] for r in both])),
                                 "neftel_mean": float(np.mean([r["neftel_tumor"] for r in both])),
                                 "n_MERIT_gt_neftel": int(sum(r["MERIT"] > r["neftel_tumor"] for r in both))}
    res["per_cohort_mean_MERIT"] = {c: float(np.mean([r["MERIT"] for k, r in pp.items() if k.startswith(c + "|")]))
                                    for c in sorted({k[0] for k in keys})}
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: res[k] for k in ("mean_auc", "n_gt_0.5", "paired_with_neftel", "per_cohort_mean_MERIT")}, indent=2))


if __name__ == "__main__":
    main()
