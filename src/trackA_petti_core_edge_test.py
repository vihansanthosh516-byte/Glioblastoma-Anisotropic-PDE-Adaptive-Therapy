"""Track A: frozen scores vs author core/edge labels on Petti/Khan GSE318562 Visium (third cohort).

Protocol: paper/trackA_petti_core_edge_prereg_LOCKED_2026-12-06.md. One run; refuses to overwrite.
Section-level pseudo-bulk (sum of counts over spots -> log CPM). Within-patient ordering
core (3) > intermediate core (2) > intermediate edge (1) > edge (0).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.io import mmread
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
X_DIR = ROOT / "data" / "external" / "trackA_petti_gse318562" / "x"
META = ROOT / "data" / "external" / "trackA_petti_15014838" / "spatial_data_metadata.txt"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_petti_core_edge" / "result.json"
LEVEL = {"core": 3, "intermediate core": 2, "intermediate edge": 1, "edge": 0}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def norm_name(s):
    return s.replace("TWBK-", "").replace("TWKI-", "")


def labels():
    out = {}
    for line in open(META).read().splitlines()[1:]:
        f = line.split("\t")
        loc, name = f[0].strip(), f[3].strip()
        if loc in LEVEL:
            out[name.replace("-0", "-0").strip()] = LEVEL[loc]
    return out


def match(label_map, sec):
    s = norm_name(sec)
    cands = {s, s.replace("-02", "-2").replace("-04", "-4")}
    for k, v in label_map.items():
        if k in cands or k.replace("-0", "-") in cands or k == s:
            return v
    return None


def load(sec_dir):
    d = next(sec_dir.glob("*filtered_feature_bc_matrix"))
    feats = [l.split("\t") for l in gzip.open(d / "features.tsv.gz", "rt").read().splitlines()]
    sym = [f[1] for f in feats]
    M = sparse.csr_matrix(mmread(str(d / "matrix.mtx.gz")))     # genes x spots
    return sym, M


def pseudobulk(sym, M):
    tot = np.asarray(M.sum(1)).ravel()
    agg = {}
    for g, v in zip(sym, tot):
        agg[g] = agg.get(g, 0.0) + v
    lib = sum(agg.values())
    return {g: np.log2(v / lib * 1e6 + 1) for g, v in agg.items()}


def spot_scores(sym, M, gene_dirs):
    """Per-spot score: mean over genes of z(log CPM) * direction."""
    lib = np.asarray(M.sum(0)).ravel()
    lib[lib == 0] = 1
    gi = {}
    for i, g in enumerate(sym):
        gi.setdefault(g, i)
    use = [(gi[g], d) for g, d in gene_dirs if g in gi]
    if not use:
        return None
    L = np.log1p(M[[i for i, _ in use]].toarray() / lib * 1e4)
    Z = (L - L.mean(1, keepdims=True)) / np.where(L.std(1, keepdims=True) == 0, 1, L.std(1, keepdims=True))
    return (Z * np.array([d for _, d in use])[:, None]).mean(0)


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT)
        return 1
    import trackA_region_transfer as T
    sigs = T.load_sigs()
    proxy = json.loads(PROXY.read_text())["genes"]
    lab = labels()
    secs = []
    for d in sorted(p for p in X_DIR.iterdir() if p.is_dir()):
        name = d.name.split("_", 1)[1]
        lvl = match(lab, name)
        if lvl is None:
            continue
        patient = norm_name(name).split("-")[0]
        sym, M = load(d)
        secs.append({"name": name, "patient": patient, "level": lvl, "pb": pseudobulk(sym, M), "sym": sym, "M": M})
    pats = {}
    for s in secs:
        pats.setdefault(s["patient"], []).append(s)
    pats = {p: v for p, v in pats.items() if len({s["level"] >= 2 for s in v}) == 2}   # need both core-side and edge-side
    scores = {"hypoxia_mes_program50": [(g, 1) for g in proxy],
              "saadawy_core": [(g, -d) for g, d in sigs["saadawy"]],
              "bastola_core": [(g, -d) for g, d in sigs["bastola"]]}
    res = {"patients": {p: [(s["name"], s["level"]) for s in v] for p, v in pats.items()}}
    for k, gd in scores.items():
        per = {}
        for p, v in pats.items():
            genes = set.intersection(*[set(s["pb"]) for s in v])
            use = [(g, d) for g, d in gd if g in genes]
            mat = np.array([[s["pb"][g] for g, _ in use] for s in v])
            z = (mat - mat.mean(0)) / np.where(mat.std(0) == 0, 1, mat.std(0))
            sec_score = (z * np.array([d for _, d in use])).mean(1)
            lv = np.array([s["level"] for s in v])
            core_side = sec_score[lv >= 2].mean()
            edge_side = sec_score[lv < 2].mean()
            sp = []
            yy = []
            for s in v:
                sc = spot_scores(s["sym"], s["M"], gd)
                sp.append(sc)
                yy.append(np.full(len(sc), int(s["level"] >= 2)))
            auc = float(roc_auc_score(np.concatenate(yy), np.concatenate(sp)))
            per[p] = {"core_minus_edge_section": float(core_side - edge_side),
                      "direction_correct": bool(core_side > edge_side),
                      "spot_auc_core_vs_edge": auc,
                      "within_patient_rho": float(spearmanr(sec_score, lv).statistic) if len(set(lv)) > 1 and len(lv) > 2 else None}
        n_ok = sum(v["direction_correct"] for v in per.values())
        res[k] = {"per_patient": per, "patients_correct": n_ok, "n_patients": len(per),
                  "mean_spot_auc": float(np.mean([v["spot_auc_core_vs_edge"] for v in per.values()])),
                  "sign_test_p_one_sided": float(0.5 ** len(per) * sum(__import__("math").comb(len(per), i) for i in range(n_ok, len(per) + 1)))}
    h = res["hypoxia_mes_program50"]
    res["verdict"] = "REPLICATED" if (h["patients_correct"] == h["n_patients"] and h["mean_spot_auc"] >= 0.70) else "NOT REPLICATED"
    res["code_sha256"] = sha(__file__)
    res["meta_sha256"] = sha(META)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
