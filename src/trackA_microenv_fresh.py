"""Track A microenvironment model (MERIT): ONE locked fresh test.
Prereg: paper/trackA_microenv_fresh_prereg_LOCKED_2026-12-11.md. Refuses to overwrite output/trackA_microenv/fresh.json.
Final model = trackA_microenv_model.train on ALL training-cache patients.
Fresh sets: (a) Patel/Tessema 2024 non-tumor nuclei (syn51862316), CE=1 vs NE=0; primary Gr4-GBM-1/2/3, exploratory Gr4-AST, Gr3-ODG.
            (b) GSE273274 non-malignant cells (CNV rule complement), GC=1 vs GS=0; primary only if the CNV rule called
                >= 20 malignant cells per side (otherwise tumor cells contaminate the non-malignant set -> exploratory).
Neftel MES-(NPC+OPC) tumor-cell AUROCs on the same samples are read from the earlier locked outputs (not recomputed).
"""
from __future__ import annotations
import csv, gzip, hashlib, json, subprocess, sys
from pathlib import Path
import numpy as np
import scipy.io, scipy.sparse as sp

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import trackA_microenv_model as M
import trackA_microenv_data as MD
import trackA_microenv_loco as ML
import trackA_position_data as PD
import trackA_position_sigs as S

OUT = ROOT / "output" / "trackA_microenv" / "fresh.json"
PX = ROOT / "data" / "external" / "patel2024_synapse"
GX = ROOT / "data" / "external" / "gse273274"
RSCRIPT = r"C:/Program Files/R/R-4.5.2/bin/Rscript.exe"
PRIMARY_PATEL = ["Gr4-GBM-1", "Gr4-GBM-2", "Gr4-GBM-3"]; EXPL_PATEL = ["Gr4-AST", "Gr3-ODG"]
GPAT = {"R1": ("GSM8425587_R1.GC", "GSM8425586_R1.GS"), "R2": ("GSM8425589_R2.GC", "GSM8425588_R2.GS"),
        "R3": ("GSM8425591_R3.GC", "GSM8425590_R3.GS")}


def patel_patients():
    ex = PX / "export"
    if not (ex / "nt_counts.mtx").exists():
        subprocess.run([RSCRIPT, str(ROOT / "src" / "trackA_microenv_patel_export.R"),
                        str(PX / "nontumorcells.integrated.rds"), str(ex), "counts"], check=True)
    X = sp.csc_matrix(scipy.io.mmread(str(ex / "nt_counts.mtx")))
    names = (ex / "nt_genes.txt").read_text().split("\n")[:X.shape[0]]
    cells = (ex / "nt_cells.txt").read_text().split("\n")[:X.shape[1]]
    lab = {r["cell"]: r for r in csv.DictReader(open(ex / "nontumor_labels.csv"))}
    pat = np.array([lab[c]["patient"] for c in cells]); y = np.array([1 if lab[c]["region"] == "CE" else 0 for c in cells])
    for p in PRIMARY_PATEL + EXPL_PATEL:
        m = pat == p
        yield p, names, X[:, m], y[m]


def gse_patients(chm):
    for pid, (core, surr) in GPAT.items():
        mats, names = [], None
        for pre in (core, surr):
            with gzip.open(GX / f"{pre}.features.tsv.gz", "rt") as fh:
                feats = [l.rstrip("\n").split("\t") for l in fh]
            with gzip.open(GX / f"{pre}.matrix.mtx.gz", "rb") as fh:
                Xm = sp.csr_matrix(scipy.io.mmread(fh))
            ge = np.array([len(f) < 3 or f[2] == "Gene Expression" for f in feats])
            names = names or [f[1] for f, k in zip(feats, ge) if k]
            mats.append(sp.csc_matrix(Xm[ge]))
        y = np.r_[np.ones(mats[0].shape[1], int), np.zeros(mats[1].shape[1], int)]
        X = sp.hstack(mats).tocsc(); names, X = PD.dedup(names, X)
        ok = np.asarray(X.sum(0)).ravel() >= 500; X, y = X[:, ok], y[ok]
        mal = PD.cnv_malignant(X, names, chm)
        nmal = (int(mal[y == 1].sum()), int(mal[y == 0].sum()))
        yield pid, names, X[:, ~mal], y[~mal], nmal


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    genes, pats = ML.load()
    sigs = S.load_benchmarks()
    rng = np.random.default_rng(M.SEED)
    model = M.train(pats, sorted(pats), genes, rng)
    res = {"C": model["C"], "inner": model["inner"], "comp_w": dict(zip(M.TYPES, model["w"].round(3).tolist())), "patients": {}}
    nefP = json.loads((ROOT / "output" / "trackA_position" / "fresh_patel2024.json").read_text())["patients"]
    nefG = json.loads((ROOT / "output" / "trackA_position" / "fresh_gse273274.json").read_text())["patients"]

    def run(key, names, X, y, primary, nef, extra=None):
        n1, n0 = int(y.sum()), int((1 - y).sum())
        rec = {"primary": primary, "n_core": n1, "n_edge": n0, **(extra or {})}
        if n1 >= MD.MIN_SIDE and n0 >= MD.MIN_SIDE:
            L, nf = MD.lognorm(names, X, genes)
            rec.update(M.score_patient(model, M.prep(L, y, genes), genes, sigs), genes_found=nf, eligible=True)
        else:
            rec.update(eligible=False, primary=False)
        rec["neftel_tumor"] = nef
        res["patients"][key] = rec
        print(key, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in rec.items() if not isinstance(b, list)}, flush=True)

    for p, names, X, y in patel_patients():
        run(f"Patel|{p}", names, X, y, p in PRIMARY_PATEL, nefP.get(p, {}).get("neftel_auc"))
    for pid, names, X, y, nmal in gse_patients(PD.chrom_map()):
        run(f"GSE273274|{pid}", names, X, y, min(nmal) >= MD.MIN_SIDE, nefG.get(pid, {}).get("neftel_auc"), {"n_malignant_called": nmal})
    prim = [r for r in res["patients"].values() if r.get("primary") and r.get("eligible")]
    meth = ["MERIT", "comp_only", "state_only", "neuron_oligo_frac", "mac_minus_mg_myeloid", "mac_minus_mg_all", "ivy_ct_vs_le"]
    res["n_primary"] = len(prim)
    res["primary_mean_auc"] = {m: float(np.nanmean([r[m] for r in prim])) for m in meth}
    res["primary_n_gt_0.5"] = {m: int(sum(r[m] > 0.5 for r in prim)) for m in meth}
    wn = [r for r in prim if r["neftel_tumor"] is not None]
    res["vs_neftel"] = {"n": len(wn), "MERIT_mean": float(np.mean([r["MERIT"] for r in wn])),
                        "neftel_mean": float(np.mean([r["neftel_tumor"] for r in wn])),
                        "n_MERIT_gt_neftel": int(sum(r["MERIT"] > r["neftel_tumor"] for r in wn))}
    best_base = max(meth[3:], key=lambda m: res["primary_mean_auc"][m])
    res["best_baseline"] = best_base
    res["verdict_replicates"] = bool(len(prim) >= 2 and res["primary_n_gt_0.5"]["MERIT"] == len(prim))
    res["verdict_beats_neftel"] = bool(len(wn) >= 2 and res["vs_neftel"]["n_MERIT_gt_neftel"] == len(wn))
    res["verdict_beats_best_baseline"] = bool(res["primary_mean_auc"]["MERIT"] > res["primary_mean_auc"][best_base])
    res["code_sha256"] = {f: hashlib.sha256((ROOT / "src" / f).read_bytes()).hexdigest()
                          for f in ("trackA_microenv_fresh.py", "trackA_microenv_model.py", "trackA_microenv_patel_export.R")}
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "patients"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
