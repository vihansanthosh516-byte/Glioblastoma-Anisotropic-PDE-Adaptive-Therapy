"""Track B QC: compute every QC score for all 147 UPenn scans (no truth read here),
plus the BraTS non-UPenn reference features and synthetic-error training set for B5.
Run: .venv/Scripts/python.exe -W ignore src/trackB_qc_scores.py
Outputs: output/trackB_qc/{scores_upenn.csv, ref_shape.csv, b5_train.csv}
"""
from __future__ import annotations

import json
import zlib
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackB_qc_lib as L  # noqa: E402

OUT = L.PROJECT_ROOT / "output" / "trackB_qc"
SEED = 20261211
N_REF = 300
N_RCA_REF = 15
N_PERT = 3


def upenn_one(args):
    sid, rca_ids = args
    rng = np.random.default_rng(SEED)
    imgs, auto = L.load_upenn(sid)
    row = {"sid": sid}
    row.update(L.shape_features(auto))
    row.update(L.intensity_features(imgs, auto))
    for tag, kw in {"v10s": dict(dmax=10, smooth=True), "v10r": dict(dmax=10, smooth=False), "v5s": dict(dmax=5, smooth=True)}.items():
        for k, v in L.iec_parts(imgs, auto, rng=np.random.default_rng(SEED), **kw).items():
            row[f"{tag}_{k}"] = v
    refs = []
    for b in rca_ids:
        ri, rs = L.load_brats(b)
        refs.append((ri, rs))
    row["rca_best_dice"] = L.rca_score(imgs, auto, refs, rng)
    return row


def brats_one(bid):
    rng = np.random.default_rng(zlib.crc32(bid.encode()) + SEED)
    imgs, seg = L.load_brats(bid)
    ref = {"bid": bid}
    ref.update(L.shape_features(seg))
    rows = []
    for k in range(N_PERT):
        p = L.perturb(seg, rng)
        r = {"bid": bid, "k": k}
        r.update(L.shape_features(p))
        r.update(L.intensity_features(imgs, p))
        r["risk"] = L.compare(p, seg)["risk"]
        rows.append(r)
    # one unperturbed copy too (risk 0)
    r = {"bid": bid, "k": -1}
    r.update(L.shape_features(seg))
    r.update(L.intensity_features(imgs, seg))
    r["risk"] = 0.0
    rows.append(r)
    return ref, rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    split = json.loads((OUT / "split.json").read_text())["split"]
    sids = [f"{p}_11" for p in sorted(split)]
    pool_ids = L.brats_non_upenn()
    rng = np.random.default_rng(SEED)
    chosen = list(rng.choice(pool_ids, N_REF + N_RCA_REF, replace=False))
    rca_ids, ref_ids = chosen[:N_RCA_REF], chosen[N_RCA_REF:]
    (OUT / "reference_ids.json").write_text(json.dumps({"n_pool_non_upenn": len(pool_ids), "rca": rca_ids, "ref": ref_ids}, indent=1))
    with ProcessPoolExecutor(7) as ex:
        up = list(ex.map(upenn_one, [(s, rca_ids) for s in sids]))
        print("upenn done", flush=True)
        br = list(ex.map(brats_one, ref_ids))
    pd.DataFrame(up).to_csv(OUT / "scores_upenn.csv", index=False)
    pd.DataFrame([r for r, _ in br]).to_csv(OUT / "ref_shape.csv", index=False)
    pd.DataFrame([x for _, rows in br for x in rows]).to_csv(OUT / "b5_train.csv", index=False)
    print("done", len(up), len(br))


if __name__ == "__main__":
    main()
