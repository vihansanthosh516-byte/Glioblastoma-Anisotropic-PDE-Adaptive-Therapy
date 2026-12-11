"""Track A microenvironment region model (MERIT: MicroEnvironment Region Inference from non-Tumor cells).
Unit: each non-malignant cell gets a score; per patient, AUROC of score for core (1) vs edge/surround (0); mean over patients.
Components (all fixed here, before any fresh data):
  typer   : fixed marker panels -> cell type by argmax of mean logCP10K over markers (min 0.5), else 'other'.
  comp    : learned per-type log-odds (core vs edge), averaged with equal weight per training cohort.
  state   : L1 logistic on within-patient z-scored logCP10K of all non-malignant cells (balanced per patient/side).
  MERIT   : z(comp) + z(state), each z-scored within the scored patient. PRIMARY.
Baselines (no training): neuron+oligodendrocyte indicator (edge-high), macrophage-minus-microglia markers on myeloid cells,
Ivy GAP CT-vs-LE signature on all non-malignant cells, Neftel MES-(NPC+OPC) on the SAME patients' tumor cells.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

MARKERS = {
    "microglia": ["P2RY12", "TMEM119", "CX3CR1", "SALL1", "CSF1R", "C1QA"],
    "macrophage": ["CD163", "TGFBI", "F13A1", "LYZ", "FCN1", "S100A9"],
    "tcell": ["CD3E", "CD2", "CD3D", "NKG7", "GZMA", "IL7R"],
    "oligodendrocyte": ["MBP", "PLP1", "MOG", "MOBP", "ST18", "CLDN11"],
    "opc": ["PDGFRA", "CSPG4", "OLIG1", "GPR17"],
    "astrocyte": ["GFAP", "AQP4", "ALDH1L1", "SLC1A2", "GJA1"],
    "neuron": ["RBFOX3", "SNAP25", "SYT1", "GAD1", "SLC17A7", "STMN2"],
    "endothelial": ["CLDN5", "PECAM1", "VWF", "FLT1"],
    "mural": ["RGS5", "PDGFRB", "ACTA2", "MYH11"],
}
TYPES = list(MARKERS) + ["other"]
MAC = ["CD163", "TGFBI", "F13A1", "ITGA4", "LYZ", "FCN1", "S100A8", "S100A9", "VCAN", "CD14"]
MG = ["P2RY12", "TMEM119", "CX3CR1", "SALL1", "CRYBB1", "SIGLEC8", "GPR34", "OLFML3"]
C_GRID = [0.001, 0.003, 0.01, 0.03]
FIT_CAP, DET, SEED, EPS = 400, 0.05, 20261211, 0.01


def type_cells(L, genes):
    gi = {g: i for i, g in enumerate(genes)}
    S = np.stack([L[:, [gi[g] for g in m if g in gi]].mean(1) if any(g in gi for g in m) else np.zeros(len(L))
                  for m in MARKERS.values()], 1)
    t = S.argmax(1); t[S.max(1) < 0.5] = len(MARKERS)
    return t


def zrows(L):
    sd = L.std(0); sd[sd == 0] = 1
    return (L - L.mean(0)) / sd


def zs(v):
    s = v.std(); return (v - v.mean()) / (s if s > 0 else 1)


def comp_weights(pats, keys):
    by = {}
    for k in keys:
        t, y = pats[k]["t"], pats[k]["y"]
        p1 = np.bincount(t[y == 1], minlength=len(TYPES)) / max(1, (y == 1).sum())
        p0 = np.bincount(t[y == 0], minlength=len(TYPES)) / max(1, (y == 0).sum())
        by.setdefault(k[0], []).append(np.log((p1 + EPS) / (p0 + EPS)))
    return np.mean([np.mean(v, 0) for v in by.values()], 0)


def fit_state(pats, keys, gsel, C, rng):
    Xs, ys, ws = [], [], []
    for k in keys:
        Z, y = pats[k]["Z"], pats[k]["y"]
        for v in (1, 0):
            idx = rng.permutation(np.where(y == v)[0])[:FIT_CAP]
            Xs.append(Z[idx][:, gsel]); ys.append(np.full(len(idx), v)); ws.append(np.full(len(idx), 0.5 / len(idx)))
    X, y, w = np.vstack(Xs), np.concatenate(ys), np.concatenate(ws)
    m = LogisticRegression(penalty="l1", C=C, solver="liblinear", max_iter=2000)
    m.fit(X, y, sample_weight=w * len(y))
    return m


def prep(L, y, genes):
    return {"L": L, "Z": zrows(L), "y": y, "t": type_cells(L, genes)}


def train(pats, keys, genes, rng):
    """Returns model dict. C picked by inner leave-one-cohort-out mean AUROC of the state term."""
    Zt = np.vstack([pats[k]["L"] for k in keys])
    gsel = np.where((Zt > 0).mean(0) >= DET)[0]
    inner = {}
    cohorts = sorted({k[0] for k in keys})
    for C in C_GRID:
        sc = []
        for h in cohorts:
            m = fit_state(pats, [k for k in keys if k[0] != h], gsel, C, rng)
            sc += [auc(pats[k]["y"], m.decision_function(pats[k]["Z"][:, gsel])) for k in keys if k[0] == h]
        inner[C] = float(np.mean(sc))
    C = max(C_GRID, key=lambda c: (inner[c], -c))
    return {"w": comp_weights(pats, keys), "state": fit_state(pats, keys, gsel, C, rng), "gsel": gsel, "C": C, "inner": inner}


def auc(y, s):
    return float(roc_auc_score(y, s)) if 0 < y.sum() < len(y) else float("nan")


def score_patient(model, P, genes, sigs):
    """All scores for one patient's non-malignant cells. sigs: dict name -> [(gene, weight)]."""
    y, t, L, Z = P["y"], P["t"], P["L"], P["Z"]
    gi = {g: i for i, g in enumerate(genes)}
    comp = model["w"][t]
    state = model["state"].decision_function(Z[:, model["gsel"]])
    out = {"MERIT": auc(y, zs(comp) + zs(state)), "comp_only": auc(y, comp), "state_only": auc(y, state)}
    out["neuron_oligo_frac"] = auc(y, -np.isin(t, [TYPES.index("neuron"), TYPES.index("oligodendrocyte")]).astype(float))
    my = np.isin(t, [TYPES.index("microglia"), TYPES.index("macrophage")])
    mac = L[:, [gi[g] for g in MAC if g in gi]].mean(1) - L[:, [gi[g] for g in MG if g in gi]].mean(1)
    out["mac_minus_mg_myeloid"] = auc(y[my], mac[my]) if my.sum() >= 10 else float("nan")
    out["mac_minus_mg_all"] = auc(y, mac)
    u = [(gi[g], w) for g, w in sigs["ivy_ct_vs_le"] if g in gi]
    out["ivy_ct_vs_le"] = auc(y, Z[:, [i for i, _ in u]] @ np.array([w for _, w in u], np.float32))
    out["n_core"], out["n_edge"], out["n_myeloid"] = int(y.sum()), int((1 - y).sum()), int(my.sum())
    out["type_frac_core"] = np.bincount(t[y == 1], minlength=len(TYPES)).tolist()
    out["type_frac_edge"] = np.bincount(t[y == 0], minlength=len(TYPES)).tolist()
    return out
