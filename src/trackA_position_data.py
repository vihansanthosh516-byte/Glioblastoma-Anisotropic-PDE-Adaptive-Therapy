"""Track A position model, Task 1: per-patient cache of malignant cells (inside vs outside enhancing tumor).
Design: docs/superpowers/specs/2026-12-10-trackA-tumorcell-position-design.md

Output: output/trackA_position/cache.npz
  genes: gene symbols (intersection across cohorts, detected in >= 1% of cached malignant cells; label-free filter)
  per patient key "<cohort>|<pid>": Z (cells x genes, float16, z-scored within patient), y (1 inside, 0 outside)
Cells capped at CAP per side per patient (fixed seed). Malignant calls: authors' labels where given, else the fixed CNV rule.
"""
from __future__ import annotations
import gzip, json, re, sys, tarfile
from pathlib import Path
import h5py
import numpy as np
import scipy.io, scipy.sparse as sp
from sklearn.mixture import GaussianMixture

ROOT = Path(__file__).resolve().parent.parent
EXT = ROOT / "data" / "external"
OUTD = ROOT / "output" / "trackA_position"
CAP, MIN_SIDE, SEED = 1000, 20, 20261210


# ---------------- helpers ----------------
def chrom_map():
    m = {}
    with gzip.open(EXT / "gse116520" / "GPL10558.annot.gz", "rt", encoding="utf-8", errors="replace") as fh:
        hdr = None
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if hdr is None:
                if l.startswith("ID\t"):
                    hdr = f; si, ci = f.index("Gene symbol"), f.index("Chromosome annotation")
                continue
            if len(f) > ci and f[si] and "///" not in f[si]:
                r = re.match(r"Chromosome (\w+),", f[ci])
                if r:
                    m[f[si]] = r.group(1)
    return m


def dedup(names, X):
    """Keep the first row per gene symbol. X is genes x cells (sparse)."""
    seen, rows, out = set(), [], []
    for i, n in enumerate(names):
        if n not in seen:
            seen.add(n); rows.append(i); out.append(n)
    return out, X[rows]


def cnv_malignant(X, names, chm):
    """Fixed rule from paper/trackA_pai_tumorcell_prereg_LOCKED_2026-12-10.md. X genes x cells counts (csc), cells >= 500 counts."""
    lib = np.asarray(X.sum(0)).ravel()
    det = np.asarray((X > 0).mean(1)).ravel() >= 0.10
    gn = [n for n, k in zip(names, det) if k]
    L = np.log2(X[det].toarray().astype(np.float32) / lib[None, :].astype(np.float32) * 1e4 + 1)
    mu = L.mean(1, keepdims=True); sd = L.std(1, keepdims=True); sd[sd == 0] = 1
    c7 = [i for i, g in enumerate(gn) if chm.get(g) == "7"]; c10 = [i for i, g in enumerate(gn) if chm.get(g) == "10"]
    cnv = ((L[c7] - mu[c7]) / sd[c7]).mean(0) - ((L[c10] - mu[c10]) / sd[c10]).mean(0)
    gm = GaussianMixture(2, random_state=0).fit(cnv[:, None])
    hi = int(np.argmax(gm.means_.ravel()))
    if abs(np.diff(gm.means_.ravel())[0]) < 0.1:
        return np.zeros(X.shape[1], bool)
    return gm.predict_proba(cnv[:, None])[:, hi] >= 0.95


def h5col(o, k):
    g = o[k]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]], dtype=object)
        return cats[g["codes"][:]]
    v = g[:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object) if v.dtype.kind in "SO" else v


# Each patient yielded as (cohort, pid, names(list), X genes x cells counts csc, y int array) -- malignant cells only.
def darmanis():
    D = EXT / "gse84465"; ch = {}
    for l in gzip.open(D / "matrix.txt.gz", "rt"):
        if l.startswith("!Sample_geo_accession"):
            ch["gsm"] = [x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
        elif l.startswith("!Sample_characteristics"):
            f = [x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
            ch[f[0].split(":")[0]] = [x.split(": ", 1)[-1] for x in f]
    M = {g: (p, t, c) for g, p, t, c in zip(ch["gsm"], ch["patient id"], ch["tissue"], ch["cell type"])}
    names, cols, info = None, [], []
    with tarfile.open(D / "RAW.tar") as tf:
        for mem in tf.getmembers():
            g = mem.name.split("_")[0]
            if M.get(g, ("", "", ""))[2] != "Neoplastic":
                continue
            txt = gzip.decompress(tf.extractfile(mem).read()).decode().splitlines()[1:]
            nm, vals = zip(*[(a.strip('"'), float(b)) for a, b in (x.rsplit(" ", 1) if "\t" not in x else x.split("\t") for x in txt)])
            names = names or [n for n in nm]
            cols.append(np.array(vals)); info.append(M[g])
    keep = [i for i, n in enumerate(names) if not n.startswith("__")]
    X = sp.csc_matrix(np.array(cols)[:, keep].T); names = [names[i] for i in keep]
    pat = np.array([i[0] for i in info]); y = np.array([1 if i[1] == "Tumor" else 0 for i in info])
    for p in sorted(set(pat)):
        m = pat == p
        yield "Darmanis", p, names, X[:, m], y[m]


def pai(chm):
    D = EXT / "gse286419"
    PAT = {"P1": ("GSM8727406_GBM1C", "GSM8727407_GBM1M"), "P4": ("GSM8727412_GBM4C", "GSM8727413_GBM4M"),
           "P6": ("GSM8727416_GBM6C", "GSM8727417_GBM6M")}
    for pid, (c, mg) in PAT.items():
        mats = []
        for pre in (c, mg):
            with gzip.open(D / f"{pre}_features.tsv.gz", "rt") as fh:
                names = [l.split("\t")[1] for l in fh]
            with gzip.open(D / f"{pre}_matrix.mtx.gz", "rb") as fh:
                mats.append(sp.csc_matrix(scipy.io.mmread(fh)))
        X = sp.hstack(mats).tocsc(); y = np.r_[np.ones(mats[0].shape[1], int), np.zeros(mats[1].shape[1], int)]
        names, X = dedup(names, X)
        ok = np.asarray(X.sum(0)).ravel() >= 500; X, y = X[:, ok], y[ok]
        mal = cnv_malignant(X, names, chm)
        yield "Pai", pid, names, X[:, mal], y[mal]


def sweden():
    for pid, core in (("SL040", {"High"}), ("SL057", {"Bulk"})):
        with h5py.File(EXT / "cxg_sweden" / f"{pid}.h5ad", "r") as h:
            o = h["obs"]; ct, zone, loc = h5col(o, "CellType"), h5col(o, "Zone"), h5col(o, "Location")
            names = list(h5col(h["var"], "feature_name"))
            inside = np.isin(zone, list(core)); outside = (zone == "Periphery") & (loc != "Cortex")
            rows = np.where((ct == "Tumor") & (inside | outside))[0]
            Xg = h["X"]; ip = Xg["indptr"][:]
            data, ind, ptr = [], [], [0]
            for r in rows:
                d = Xg["data"][ip[r]:ip[r + 1]]; i = Xg["indices"][ip[r]:ip[r + 1]]
                data.append(d); ind.append(i); ptr.append(ptr[-1] + len(d))
            X = sp.csr_matrix((np.concatenate(data), np.concatenate(ind), np.array(ptr)), shape=(len(rows), len(names))).T.tocsc()
        names, X = dedup(names, X)
        yield "Sweden", pid, names, X, inside[rows].astype(int)


def gbmap():
    with h5py.File(EXT / "gbmap" / "core_gbmap.h5ad", "r") as h:
        o = h["obs"]
        sec, au, don, l1 = (h5col(o, k) for k in ("sector", "author", "donor_id", "annotation_level_1"))
        Xg, var = h["raw"]["X"], h["raw"]["var"]
        names = list(h5col(var, "feature_name") if "feature_name" in var else h5col(var, "_index"))
        ip = Xg["indptr"][:]
        for p in sorted(set(don[(sec != "unknown") & (au != "Darmanis2017")])):
            rows = np.where((don == p) & (sec != "unknown") & (l1 == "Neoplastic") & (au != "Darmanis2017"))[0]
            if len(rows) == 0:
                continue
            data, ind, ptr = [], [], [0]
            for r in rows:
                d = Xg["data"][ip[r]:ip[r + 1]]; i = Xg["indices"][ip[r]:ip[r + 1]]
                data.append(d); ind.append(i); ptr.append(ptr[-1] + len(d))
            X = sp.csr_matrix((np.concatenate(data), np.concatenate(ind), np.array(ptr)), shape=(len(rows), len(names))).T.tocsc()
            nm, X = dedup(names, X)
            yield "GBmap", str(p), nm, X, (sec[rows] == "Core").astype(int)


def wu2025(chm):
    D = EXT / "gse274986"
    LAB = {"6419": {"A": 0, "B": 0, "C": 1, "D": 1}, "6425": {"A": 0, "C": 1, "D": 1, "E": 1, "F": 0, "G": 0},
           "6467": {"A": 0, "B": 0, "C": 0, "D": 1, "E": 1, "F": 0}, "6509": {"A": 0, "B": 1, "C": 1, "D": 1, "E": 0},
           "6514": {"A": 1, "B": 1, "C": 1, "D": 0}}
    for pid, labs in LAB.items():
        mats, ys, names0 = [], [], None
        for s, lab in labs.items():
            pre = next(D.glob(f"GSM*_{pid}_{s}_features.tsv.gz")).name.replace("_features.tsv.gz", "")
            with gzip.open(D / f"{pre}_features.tsv.gz", "rt") as fh:
                feats = [l.rstrip("\n").split("\t") for l in fh]
            with gzip.open(D / f"{pre}_matrix.mtx.gz", "rb") as fh:
                X = sp.csr_matrix(scipy.io.mmread(fh))
            ge = np.array([len(f) < 3 or f[2] == "Gene Expression" for f in feats])
            names0 = names0 or [f[1] for f, k in zip(feats, ge) if k]
            mats.append(sp.csc_matrix(X[ge])); ys += [lab] * X.shape[1]
        X = sp.hstack(mats).tocsc(); y = np.array(ys)
        names, X = dedup(names0, X)
        ok = np.asarray(X.sum(0)).ravel() >= 500; X, y = X[:, ok], y[ok]
        mal = cnv_malignant(X, names, chm)
        yield "Wu2025", pid, names, X[:, mal], y[mal]


def all_patients():
    chm = chrom_map()
    yield from darmanis()
    yield from pai(chm)
    yield from sweden()
    yield from gbmap()
    yield from wu2025(chm)


def build_cache() -> Path:
    rng = np.random.default_rng(SEED)
    kept, gene_sets, summary = [], [], []
    for cohort, pid, names, X, y in all_patients():
        n1, n0 = int(y.sum()), int((1 - y).sum())
        summary.append({"cohort": cohort, "pid": pid, "n_inside": n1, "n_outside": n0})
        if n1 < MIN_SIDE or n0 < MIN_SIDE:
            continue
        idx = np.concatenate([rng.permutation(np.where(y == v)[0])[:CAP] for v in (1, 0)])
        Xs = X[:, idx]; ys = y[idx]
        lib = np.asarray(Xs.sum(0)).ravel()
        kept.append((cohort, pid, names, Xs, ys, lib)); gene_sets.append(set(names))
        summary[-1]["eligible"] = True
        print(cohort, pid, n1, n0, flush=True)
    common = set.intersection(*gene_sets)
    # label-free detection filter over all cached malignant cells
    det_num, det_den = {}, 0
    for _, _, names, Xs, _, _ in kept:
        gi = {g: i for i, g in enumerate(names)}
        rows = [gi[g] for g in sorted(common)]
        frac = np.asarray((Xs[rows] > 0).sum(1)).ravel()
        for g, f in zip(sorted(common), frac):
            det_num[g] = det_num.get(g, 0) + f
        det_den += Xs.shape[1]
    genes = [g for g in sorted(common) if det_num[g] / det_den >= 0.01]
    arrays = {"genes": np.array(genes, dtype=object)}
    for cohort, pid, names, Xs, ys, lib in kept:
        gi = {g: i for i, g in enumerate(names)}
        L = np.log2(Xs[[gi[g] for g in genes]].toarray().astype(np.float32) / lib[None, :] * 1e4 + 1).T
        sd = L.std(0); sd[sd == 0] = 1
        arrays[f"Z|{cohort}|{pid}"] = ((L - L.mean(0)) / sd).astype(np.float16)
        arrays[f"y|{cohort}|{pid}"] = ys.astype(np.int8)
    OUTD.mkdir(parents=True, exist_ok=True)
    out = OUTD / "cache.npz"
    np.savez(out, **arrays)
    (OUTD / "cache_summary.json").write_text(json.dumps({"n_genes": len(genes), "cap_per_side": CAP, "patients": summary}, indent=2))
    return out


if __name__ == "__main__":
    print(build_cache())
