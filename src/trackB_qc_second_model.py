"""Track B QC baselines B6 (pairwise Dice with an independent segmenter; best family in the
Zenk et al. failure-detection benchmark) and B7 (CONSeg-style uncertainty ratio, approximated).
Second segmenter: the project's nnU-Net 3d_fullres (Dataset501_PTGlioma, trained on 1,190 BraTS-2024
post-treatment cases, inputs T1Gd + FLAIR). Re-implemented in plain PyTorch (nnunetv2 could not
be installed). Deviations from nnU-Net inference: no mirroring TTA, tile step 0.5, Gaussian tiles.
No truth is read. Run: .venv/Scripts/python.exe -W ignore src/trackB_qc_second_model.py
Writes output/trackB_qc/second_model.csv (+ predicted masks in output/trackB_qc/second_model_masks/).
"""
from __future__ import annotations

import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import torch
import torch.nn as nn

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackB_qc_lib as L  # noqa: E402

OUT = L.PROJECT_ROOT / "output" / "trackB_qc"
CKPT = (L.PROJECT_ROOT / "kaggle_run" / "out_ptglioma_train_v4" / "nnUNet_results" / "Dataset501_PTGlioma"
        / "nnUNetTrainer_VIG250__nnUNetPlans__3d_fullres" / "fold_all" / "checkpoint_final.pth")
FEAT = [32, 64, 128, 256, 320, 320]
STRIDES = [(1, 1, 1), (2, 2, 2), (2, 2, 2), (2, 2, 2), (2, 2, 2), (2, 2, 1)]
PATCH = (128, 160, 112)
MAP = np.array([0, 1, 2, 4, 0], np.uint8)  # netc->1, snfh->2, et->4, cavity->0


class CNR(nn.Module):
    def __init__(self, cin, cout, stride):
        super().__init__()
        self.conv = nn.Conv3d(cin, cout, 3, stride, 1, bias=True)
        self.norm = nn.InstanceNorm3d(cout, eps=1e-5, affine=True)

    def forward(self, x):
        return nn.functional.leaky_relu(self.norm(self.conv(x)), 0.01)


class Stack(nn.Module):
    def __init__(self, cin, cout, stride):
        super().__init__()
        self.convs = nn.ModuleList([CNR(cin, cout, stride), CNR(cout, cout, 1)])

    def forward(self, x):
        for c in self.convs:
            x = c(x)
        return x


class Net(nn.Module):
    def __init__(self, cin=2, ncls=5):
        super().__init__()
        enc, c = [], cin
        for f, s in zip(FEAT, STRIDES):
            enc.append(nn.Sequential(Stack(c, f, s)))
            c = f
        self.enc = nn.ModuleList(enc)
        self.tc, self.dec, self.seg = nn.ModuleList(), nn.ModuleList(), nn.ModuleList()
        for i in range(5):
            fin, fout, s = FEAT[5 - i], FEAT[4 - i], STRIDES[5 - i]
            self.tc.append(nn.ConvTranspose3d(fin, fout, s, s, bias=True))
            self.dec.append(Stack(2 * fout, fout, 1))
            self.seg.append(nn.Conv3d(fout, ncls, 1, bias=True))

    def forward(self, x):
        skips = []
        for e in self.enc:
            x = e(x)
            skips.append(x)
        x = skips[-1]
        for i in range(5):
            x = self.dec[i](torch.cat([self.tc[i](x), skips[-(i + 2)]], 1))
        return self.seg[4](x)


def load_net():
    sd = torch.load(CKPT, map_location="cpu", weights_only=False)["network_weights"]
    new = {}
    for k, v in sd.items():
        if "all_modules" in k or k.startswith("decoder.encoder"):
            continue
        k2 = (k.replace("encoder.stages.", "enc.").replace("decoder.stages.", "dec.")
              .replace("decoder.transpconvs.", "tc.").replace("decoder.seg_layers.", "seg."))
        new[k2] = v
    net = Net()
    missing, unexpected = net.load_state_dict(new, strict=True), None
    return net.eval()


def gaussian(shape, sigma_scale=1 / 8):
    g = np.zeros(shape, np.float32)
    g[tuple(s // 2 for s in shape)] = 1
    from scipy.ndimage import gaussian_filter
    g = gaussian_filter(g, [s * sigma_scale for s in shape])
    g = g / g.max()
    g[g == 0] = g[g > 0].min()
    return torch.tensor(g)


@torch.no_grad()
def predict(net, t1gd, flair, gw):
    # nibabel (x,y,z) -> SimpleITK order (z,y,x)
    x = np.stack([t1gd, flair]).transpose(0, 3, 2, 1).astype(np.float32)
    nz = (x != 0).any(0)
    bb = [np.nonzero(nz.any(axis=tuple(j for j in range(3) if j != a)))[0] for a in range(3)]
    sl = tuple(slice(b[0], b[-1] + 1) for b in bb)
    xc, m = x[(slice(None),) + sl], nz[sl]
    for c in range(2):
        v = xc[c][m]
        xc[c] = np.where(m, (xc[c] - v.mean()) / (v.std() + 1e-8), 0)
    shp = xc.shape[1:]
    pad = [max(p - s, 0) for p, s in zip(PATCH, shp)]
    xc = np.pad(xc, [(0, 0)] + [(0, p) for p in pad])
    S = xc.shape[1:]
    starts = [sorted({min(i, s - p) for i in range(0, max(s - p, 0) + 1, p // 2)} | {max(s - p, 0)}) for s, p in zip(S, PATCH)]
    acc = torch.zeros((5,) + S)
    wsum = torch.zeros(S)
    xt = torch.tensor(xc)
    for a in starts[0]:
        for b in starts[1]:
            for c in starts[2]:
                sl2 = (slice(a, a + PATCH[0]), slice(b, b + PATCH[1]), slice(c, c + PATCH[2]))
                out = torch.softmax(net(xt[(slice(None),) + sl2][None])[0], 0)
                acc[(slice(None),) + sl2] += out * gw
                wsum[sl2] += gw
    prob = (acc / wsum)[:, : shp[0], : shp[1], : shp[2]].numpy()
    full = np.zeros((5,) + nz.shape, np.float32)
    full[0] = 1
    full[(slice(None),) + sl] = prob
    return full.transpose(0, 3, 2, 1)  # back to (x,y,z)


def main():
    torch.set_num_threads(8)
    net = load_net()
    gw = gaussian(PATCH)
    sc = pd.read_csv(OUT / "scores_upenn.csv")
    mdir = OUT / "second_model_masks"
    mdir.mkdir(exist_ok=True)
    done = pd.read_csv(OUT / "second_model.csv") if (OUT / "second_model.csv").exists() else pd.DataFrame(columns=["sid"])
    rows = done.to_dict("records")
    for sid in sc["sid"]:
        if sid in set(done["sid"]):
            continue
        imgs, auto = L.load_upenn(sid)
        raw = {m: np.asarray(nib.load(str(L.UP / "images_structural" / sid / f"{sid}_{m}.nii.gz")).dataobj) for m in ("T1GD", "FLAIR")}
        p = predict(net, raw["T1GD"], raw["FLAIR"], gw)
        lab = MAP[p.argmax(0)]
        nib.save(nib.Nifti1Image(lab, np.eye(4)), str(mdir / f"{sid}_second.nii.gz"))
        cmp = L.compare(lab, auto)  # agreement between two models (not truth)
        tumor_p = 1 - p[0] - p[4]
        unc = ((tumor_p > 0.1) & (tumor_p < 0.9)).sum()
        rows.append({"sid": sid, "B6_pairwise": cmp["risk"], "B7_conseg_ur": unc / max((tumor_p >= 0.5).sum(), 1)})
        pd.DataFrame(rows).to_csv(OUT / "second_model.csv", index=False)
        print(sid, rows[-1], flush=True)


if __name__ == "__main__":
    main()
