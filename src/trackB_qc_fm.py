"""Track B QC baseline B3: frozen foundation-model, mask-aware Mahalanobis distance
(after arXiv 2611.30582). Stand-in: DINOv2-small (DINOv3 is gated). No truth read.
Per scan: 5 axial slices with the largest WT area; RGB = (T1GD, FLAIR, label/4); crop to the
tumor box + 16 px, resize 224; patch tokens pooled with weight 1 + 4 * mask fraction.
Distance: PCA(32) + Ledoit-Wolf Mahalanobis to expert masks of the BraTS non-UPenn reference.
Run: .venv/Scripts/python.exe -W ignore src/trackB_qc_fm.py   (appends B3_fm_mahal to scores_upenn.csv)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from sklearn.covariance import LedoitWolf
from sklearn.decomposition import PCA
from transformers import AutoModel

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackB_qc_lib as L  # noqa: E402

OUT = L.PROJECT_ROOT / "output" / "trackB_qc"
MEAN = torch.tensor([0.485, 0.456, 0.406]).view(1, 3, 1, 1)
STD = torch.tensor([0.229, 0.224, 0.225]).view(1, 3, 1, 1)


def to01(x):
    lo, hi = np.percentile(x, [1, 99]) if x.any() else (0, 1)
    return np.clip((x - lo) / (hi - lo + 1e-6), 0, 1)


@torch.no_grad()
def embed(model, imgs, lab):
    wt = L.region(lab, "WT")
    area = wt.sum((0, 1))
    zs = np.argsort(area)[::-1][:5]
    zs = [z for z in zs if area[z] > 0] or [lab.shape[2] // 2]
    batch, wts = [], []
    for z in zs:
        m = wt[:, :, z]
        if m.any():
            ii, jj = np.nonzero(m)
            a0, a1 = max(ii.min() - 16, 0), min(ii.max() + 17, m.shape[0])
            b0, b1 = max(jj.min() - 16, 0), min(jj.max() + 17, m.shape[1])
        else:
            a0, a1, b0, b1 = 0, m.shape[0], 0, m.shape[1]
        ch = [to01(imgs["T1GD"][a0:a1, b0:b1, z]), to01(imgs["FLAIR"][a0:a1, b0:b1, z]), lab[a0:a1, b0:b1, z] / 4.0]
        t = torch.tensor(np.stack(ch), dtype=torch.float32)[None]
        t = F.interpolate(t, size=(224, 224), mode="bilinear", align_corners=False)
        mk = F.interpolate(torch.tensor(m[a0:a1, b0:b1], dtype=torch.float32)[None, None], size=(16, 16), mode="area")
        batch.append((t - MEAN) / STD)
        wts.append(1 + 4 * mk.flatten())
    x = torch.cat(batch)
    tok = model(pixel_values=x).last_hidden_state[:, 1:, :]  # (S, 256, 384)
    w = torch.stack(wts)[..., None]
    return ((tok * w).sum(1) / w.sum(1)).mean(0).numpy()


def main():
    torch.set_num_threads(8)
    model = AutoModel.from_pretrained("facebook/dinov2-small").eval()
    ref_ids = json.loads((OUT / "reference_ids.json").read_text())["ref"]
    R = np.stack([embed(model, *L.load_brats(b)) for b in ref_ids])
    sc = pd.read_csv(OUT / "scores_upenn.csv")
    U = np.stack([embed(model, *L.load_upenn(s)) for s in sc["sid"]])
    pca = PCA(32, random_state=0).fit(R)
    lw = LedoitWolf().fit(pca.transform(R))
    sc["B3_fm_mahal"] = lw.mahalanobis(pca.transform(U))
    sc.to_csv(OUT / "scores_upenn.csv", index=False)
    np.save(OUT / "fm_ref_emb.npy", R)
    print("B3 done", R.shape, U.shape)


if __name__ == "__main__":
    main()
