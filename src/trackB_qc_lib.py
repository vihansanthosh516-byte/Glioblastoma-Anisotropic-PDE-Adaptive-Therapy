"""Track B QC library: loading, truth, shape features, baselines, and the image-evidence
consistency (IEC) score. No outcome data is read here except by `truth()`.
Labels (BraTS): 1 NCR, 2 ED, 4 ET. Regions WT={1,2,4}, TC={1,4}, ET={4}.
"""
from __future__ import annotations

from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import measure
from sklearn.covariance import LedoitWolf
from sklearn.discriminant_analysis import QuadraticDiscriminantAnalysis

PROJECT_ROOT = Path(__file__).resolve().parent.parent
UP = PROJECT_ROOT / "data" / "external" / "upenn_hf"
BRATS = PROJECT_ROOT / "data" / "brats"
BRATS_MAP = PROJECT_ROOT / "data" / "external" / "brats2021_map" / "BraTS2021_MappingToTCIA.xlsx"
MODS = ("T1", "T1GD", "T2", "FLAIR")
BRATS_MODS = {"T1": "t1", "T1GD": "t1ce", "T2": "t2", "FLAIR": "flair"}
REGIONS = {"WT": (1, 2, 4), "TC": (1, 4), "ET": (4,)}


def _load(p):
    return np.asarray(nib.load(str(p)).dataobj)


def znorm(img):
    img = img.astype(np.float32)
    m = img > 0
    if m.sum() < 100:
        return img
    mu, sd = img[m].mean(), img[m].std() + 1e-6
    out = np.zeros_like(img)
    out[m] = (img[m] - mu) / sd
    return out


def load_upenn(sid):
    imgs = {m: znorm(_load(UP / "images_structural" / sid / f"{sid}_{m}.nii.gz")) for m in MODS}
    auto = _load(UP / "automated_segm" / f"{sid}_automated_approx_segm.nii.gz").astype(np.uint8)
    return imgs, auto


def load_brats(bid):
    d = BRATS / bid
    imgs = {m: znorm(_load(d / f"{bid}_{s}.nii.gz")) for m, s in BRATS_MODS.items()}
    seg = _load(d / f"{bid}_seg.nii.gz").astype(np.uint8)
    return imgs, seg


def brats_non_upenn():
    m = pd.read_excel(BRATS_MAP)
    col = "Data Collection (as on TCIA+additional)"
    up = m[col].astype(str).str.contains("UPENN", case=False)
    ids = set(m.loc[~up, "BraTS2021 ID"].astype(str))
    have = {p.name for p in BRATS.iterdir() if p.is_dir()}
    return sorted(ids & have)


def region(lab, r):
    return np.isin(lab, REGIONS[r])


def dice(a, b):
    sa, sb = a.sum(), b.sum()
    if sa == 0 and sb == 0:
        return 1.0
    return float(2 * np.logical_and(a, b).sum() / (sa + sb))


def compare(pred, ref):
    """risk = 1 - mean Dice over WT/TC/ET; plus volumes (mm^3 at 1 mm)."""
    d = {r: dice(region(pred, r), region(ref, r)) for r in REGIONS}
    out = {f"dice_{r}": v for r, v in d.items()}
    out["risk"] = 1.0 - float(np.mean(list(d.values())))
    for r in ("TC", "ET"):
        out[f"vol_pred_{r}"] = float(region(pred, r).sum())
        out[f"vol_ref_{r}"] = float(region(ref, r).sum())
    return out


def truth(sid, auto):
    p = UP / "images_segm" / f"{sid}_segm.nii.gz"
    if not p.exists():
        raise FileNotFoundError(f"truth not available (test locked?): {sid}")
    return compare(auto, _load(p).astype(np.uint8))


# ---------------- shape features (radiomics-style, computed by hand) ----------------
def _shape(m):
    v = float(m.sum())
    if v < 1:
        return dict(logv=0.0, sph=0.0, ncomp=0.0, frac_main=0.0, elong=0.0, flat=0.0, extent=0.0)
    lab, n = ndi.label(m, structure=np.ones((3, 3, 3)))
    sizes = ndi.sum(m, lab, range(1, n + 1))
    sl = ndi.find_objects(m.astype(np.uint8))[0]
    sub = np.pad(m[sl], 1)
    try:
        verts, faces, _, _ = measure.marching_cubes(sub.astype(np.float32), 0.5)
        area = measure.mesh_surface_area(verts, faces)
    except Exception:
        area = 6 * v
    sph = (np.pi ** (1 / 3)) * (6 * v) ** (2 / 3) / max(area, 1e-6)
    pts = np.argwhere(m).astype(np.float64)
    if len(pts) > 20000:
        pts = pts[np.random.default_rng(0).choice(len(pts), 20000, replace=False)]
    ev = np.sort(np.linalg.eigvalsh(np.cov(pts.T) + 1e-9 * np.eye(3)))[::-1]
    bbox = np.prod([s.stop - s.start for s in sl])
    return dict(logv=np.log1p(v), sph=sph, ncomp=float(np.log1p(n)), frac_main=float(sizes.max() / v),
                elong=float(np.sqrt(ev[1] / ev[0])), flat=float(np.sqrt(ev[2] / ev[0])), extent=v / bbox)


def shape_features(lab):
    f = {}
    for r in REGIONS:
        for k, v in _shape(region(lab, r)).items():
            f[f"{r}_{k}"] = v
    wt, tc, et = (region(lab, r).sum() for r in ("WT", "TC", "ET"))
    f["tc_over_wt"] = tc / max(wt, 1)
    f["et_over_tc"] = et / max(tc, 1)
    return f


class ShapeDistance:
    """B2: Mahalanobis distance of mask shape features to a reference of expert masks."""

    def fit(self, feats: pd.DataFrame):
        self.cols = list(feats.columns)
        X = feats[self.cols].to_numpy(float)
        self.mu, self.sd = X.mean(0), X.std(0) + 1e-9
        self.lw = LedoitWolf().fit((X - self.mu) / self.sd)
        return self

    def score(self, feats: pd.DataFrame):
        X = (feats[self.cols].to_numpy(float) - self.mu) / self.sd
        return self.lw.mahalanobis(X)


# ---------------- generic intensity features (for learned regressor B5) ----------------
def intensity_features(imgs, lab):
    f = {}
    shell = ndi.binary_dilation(region(lab, "WT"), iterations=3) & ~region(lab, "WT") & (imgs["T1"] != 0)
    masks = {"WT": region(lab, "WT"), "TC": region(lab, "TC"), "ET": region(lab, "ET"), "shell": shell}
    for mn, m in masks.items():
        for mod in MODS:
            x = imgs[mod][m]
            if x.size < 5:
                f.update({f"{mn}_{mod}_{s}": 0.0 for s in ("mean", "sd", "p10", "p90")})
                continue
            f[f"{mn}_{mod}_mean"] = float(x.mean())
            f[f"{mn}_{mod}_sd"] = float(x.std())
            f[f"{mn}_{mod}_p10"], f[f"{mn}_{mod}_p90"] = (float(q) for q in np.percentile(x, [10, 90]))
    return f


# ---------------- synthetic mask errors (training data for B5) ----------------
def perturb(seg, rng):
    lab = seg.copy()
    ops = rng.choice(["dil_wt", "ero_wt", "dil_et", "ero_et", "swap", "drop", "shift", "blob"], size=rng.integers(1, 4), replace=False)
    ball = ndi.generate_binary_structure(3, 1)
    for op in ops:
        k = int(rng.integers(1, 7))
        wt, tc, et = region(lab, "WT"), region(lab, "TC"), region(lab, "ET")
        if op == "dil_wt":
            lab[ndi.binary_dilation(wt, ball, k) & ~wt & (lab == 0)] = 2
        elif op == "ero_wt":
            lab[wt & ~ndi.binary_erosion(wt, ball, k) & (lab == 2)] = 0
        elif op == "dil_et":
            lab[ndi.binary_dilation(et, ball, k) & tc & ~et] = 4
        elif op == "ero_et":
            lab[et & ~ndi.binary_erosion(et, ball, k)] = 1
        elif op == "swap":
            c = np.argwhere(tc)
            if len(c):
                p = c[rng.integers(len(c))]
                zz, yy, xx = np.ogrid[: lab.shape[0], : lab.shape[1], : lab.shape[2]]
                r = rng.integers(4, 12)
                m = ((zz - p[0]) ** 2 + (yy - p[1]) ** 2 + (xx - p[2]) ** 2 <= r * r) & tc
                n1, n4 = m & (lab == 1), m & (lab == 4)
                lab[n1], lab[n4] = 4, 1
        elif op == "drop":
            cl, n = ndi.label(tc)
            if n > 1:
                lab[cl == int(rng.integers(1, n + 1))] = 2
        elif op == "shift":
            sh = rng.integers(-k, k + 1, size=3)
            lab = np.roll(lab, tuple(int(s) for s in sh), axis=(0, 1, 2))
        elif op == "blob":
            c = np.argwhere(ndi.binary_dilation(wt, ball, 8) & ~wt)
            if len(c):
                p = c[rng.integers(len(c))]
                zz, yy, xx = np.ogrid[: lab.shape[0], : lab.shape[1], : lab.shape[2]]
                r = rng.integers(2, 7)
                b = (zz - p[0]) ** 2 + (yy - p[1]) ** 2 + (xx - p[2]) ** 2 <= r * r
                lab[b & (lab == 0)] = int(rng.choice([2, 4]))
    return lab


# ---------------- B4: simplified reverse classification accuracy ----------------
def _vox_feats(imgs, idx):
    return np.stack([imgs[m][idx] for m in MODS], 1)


def rca_score(imgs, lab, refs, rng, n_train=20000, step=2):
    """Train a voxel classifier (QDA on 4 intensities) on this scan with its own mask, apply to
    reference scans with expert masks, return max over refs of mean Dice (higher = better mask)."""
    brain = imgs["T1"] != 0
    idx = np.nonzero(brain)
    pick = rng.choice(len(idx[0]), min(n_train, len(idx[0])), replace=False)
    # stratify: always include tumor voxels
    tum = np.nonzero(brain & (lab > 0))
    tp = rng.choice(len(tum[0]), min(n_train, len(tum[0])), replace=False) if len(tum[0]) else []
    sel = tuple(np.concatenate([idx[a][pick], tum[a][tp]]) for a in range(3))
    X, y = _vox_feats(imgs, sel), lab[sel]
    if len(np.unique(y)) < 2:
        return 0.0
    clf = QuadraticDiscriminantAnalysis(reg_param=0.05).fit(X, y)
    best = 0.0
    for rimgs, rseg in refs:
        sub = tuple(slice(None, None, step) for _ in range(3))
        rb = rimgs["T1"][sub] != 0
        ri = np.nonzero(rb)
        pred = np.zeros(rb.shape, np.uint8)
        pred[ri] = clf.predict(np.stack([rimgs[m][sub][ri] for m in MODS], 1))
        pred = ndi.median_filter(pred, 3)
        d = np.mean([dice(region(pred, r), region(rseg[sub], r)) for r in REGIONS])
        best = max(best, d)
    return best


# ---------------- New method: image-evidence consistency (IEC) ----------------
IEC_SPEC = {
    # region: (positive set, domain, modalities)
    "WT": ("WT", "near", ("FLAIR", "T2")),
    "TC": ("TC", "WT", ("T1GD", "T1", "T2")),
    "ET": ("ET", "TC", ("T1GD", "T1")),
}


def iec_parts(imgs, lab, dmax=10, smooth=True, rng=None):
    """For each region: fit QDA (region vs rest of its domain) on this scan's own mask, using only
    image intensities; return 1 - Dice(mask region, classifier region) inside the domain, and the
    disputed volume relative to region size. High = the image disagrees with the mask."""
    rng = rng or np.random.default_rng(0)
    brain = imgs["T1"] != 0
    wt = region(lab, "WT")
    near = brain & (ndi.distance_transform_edt(~wt) <= dmax) if wt.any() else brain & False
    feats = {m: imgs[m] for m in MODS}
    if smooth:
        feats.update({m + "_s": ndi.uniform_filter(imgs[m], 3) for m in MODS})
    out = {}
    for r, (pos, dom, mods) in IEC_SPEC.items():
        R = region(lab, pos)
        D = near if dom == "near" else region(lab, dom)
        names = list(mods) + ([m + "_s" for m in mods] if smooth else [])
        idx = np.nonzero(D)
        if len(idx[0]) < 50 or R[D].sum() < 10 or (~R[D]).sum() < 10:
            out[f"iec_{r}"] = 0.0 if R.sum() == 0 else 1.0
            out[f"disp_{r}"] = out[f"iec_{r}"]
            continue
        X = np.stack([feats[n][idx] for n in names], 1)
        y = R[idx]
        fit = rng.choice(len(y), min(len(y), 60000), replace=False)
        clf = QuadraticDiscriminantAnalysis(reg_param=0.05).fit(X[fit], y[fit])
        yh = np.zeros(lab.shape, bool)
        yh[idx] = clf.predict(X).astype(bool)
        yh = ndi.binary_opening(yh) & D
        out[f"iec_{r}"] = 1.0 - dice(R & D, yh)
        out[f"disp_{r}"] = float(np.logical_xor(R & D, yh).sum() / max(R.sum(), 1))
    return out
