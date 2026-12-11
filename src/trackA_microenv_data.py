"""Track A microenvironment region model: per-patient cache of NON-malignant cells (core vs edge/surround).
Same raw sources, region labels and malignant calls as src/trackA_position_data.py; here we keep the complement.
Non-malignant: Darmanis cell type != Neoplastic; Sweden CellType != Tumor; GBmap annotation_level_1 != Neoplastic;
Pai / Wu2025: cells >= 500 counts not called malignant by the fixed CNV rule.
Output: output/trackA_microenv/cache.npz  genes; per patient L|key (cells x genes logCP10K float16), y|key.
"""
from __future__ import annotations
import gzip, json, sys, tarfile
from pathlib import Path
import h5py
import numpy as np
import scipy.io, scipy.sparse as sp

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import trackA_position_data as PD
EXT = PD.EXT
OUTD = ROOT / "output" / "trackA_microenv"
CAP, MIN_SIDE, SEED = 1500, 20, 20261211


def rows_csc(Xg, rows, n):
    ip = Xg["indptr"][:]
    data, ind, ptr = [], [], [0]
    for r in rows:
        d = Xg["data"][ip[r]:ip[r + 1]]; i = Xg["indices"][ip[r]:ip[r + 1]]
        data.append(d); ind.append(i); ptr.append(ptr[-1] + len(d))
    return sp.csr_matrix((np.concatenate(data), np.concatenate(ind), np.array(ptr)), shape=(len(rows), n)).T.tocsc()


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
            if g not in M or M[g][2] == "Neoplastic":
                continue
            txt = gzip.decompress(tf.extractfile(mem).read()).decode().splitlines()[1:]
            nm, vals = zip(*[(a.strip('"'), float(b)) for a, b in (x.rsplit(" ", 1) if "\t" not in x else x.split("\t") for x in txt)])
            names = names or list(nm)
            cols.append(np.array(vals)); info.append(M[g])
    keep = [i for i, n in enumerate(names) if not n.startswith("__")]
    X = sp.csc_matrix(np.array(cols)[:, keep].T); names = [names[i] for i in keep]
    pat = np.array([i[0] for i in info]); y = np.array([1 if i[1] == "Tumor" else 0 for i in info])
    for p in sorted(set(pat)):
        m = pat == p
        yield "Darmanis", p, names, X[:, m], y[m]


def tenx_nonmal(mats, y, names, chm):
    X = sp.hstack(mats).tocsc()
    names, X = PD.dedup(names, X)
    ok = np.asarray(X.sum(0)).ravel() >= 500; X, y = X[:, ok], y[ok]
    mal = PD.cnv_malignant(X, names, chm)
    return names, X[:, ~mal], y[~mal]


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
        y = np.r_[np.ones(mats[0].shape[1], int), np.zeros(mats[1].shape[1], int)]
        yield ("Pai", pid) + tenx_nonmal(mats, y, names, chm)


def sweden():
    for pid, core in (("SL040", {"High"}), ("SL057", {"Bulk"})):
        with h5py.File(EXT / "cxg_sweden" / f"{pid}.h5ad", "r") as h:
            o = h["obs"]; ct, zone, loc = PD.h5col(o, "CellType"), PD.h5col(o, "Zone"), PD.h5col(o, "Location")
            names = list(PD.h5col(h["var"], "feature_name"))
            inside = np.isin(zone, list(core)); outside = (zone == "Periphery") & (loc != "Cortex")
            rows = np.where((ct != "Tumor") & (inside | outside))[0]
            X = rows_csc(h["X"], rows, len(names))
        names, X = PD.dedup(names, X)
        yield "Sweden", pid, names, X, inside[rows].astype(int)


def gbmap():
    with h5py.File(EXT / "gbmap" / "core_gbmap.h5ad", "r") as h:
        o = h["obs"]
        sec, au, don, l1 = (PD.h5col(o, k) for k in ("sector", "author", "donor_id", "annotation_level_1"))
        Xg, var = h["raw"]["X"], h["raw"]["var"]
        names = list(PD.h5col(var, "feature_name") if "feature_name" in var else PD.h5col(var, "_index"))
        for p in sorted(set(don[(sec != "unknown") & (au != "Darmanis2017")])):
            rows = np.where((don == p) & (sec != "unknown") & (l1 != "Neoplastic") & (au != "Darmanis2017"))[0]
            if len(rows) == 0:
                continue
            nm, X = PD.dedup(names, rows_csc(Xg, rows, len(names)))
            yield "GBmap", str(p), nm, X, (sec[rows] == "Core").astype(int)


def wu2025(chm):
    D = EXT / "gse274986"
    for pid, labs in {"6419": {"A": 0, "B": 0, "C": 1, "D": 1}, "6425": {"A": 0, "C": 1, "D": 1, "E": 1, "F": 0, "G": 0},
                      "6467": {"A": 0, "B": 0, "C": 0, "D": 1, "E": 1, "F": 0}, "6509": {"A": 0, "B": 1, "C": 1, "D": 1, "E": 0},
                      "6514": {"A": 1, "B": 1, "C": 1, "D": 0}}.items():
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
        yield ("Wu2025", pid) + tenx_nonmal(mats, np.array(ys), names0, chm)


def all_patients():
    chm = PD.chrom_map()
    yield from darmanis(); yield from pai(chm); yield from sweden(); yield from gbmap(); yield from wu2025(chm)


def lognorm(names, X, genes):
    """cells x genes logCP10K over `genes` (0 where absent)."""
    gi = {g: i for i, g in enumerate(names)}
    lib = np.asarray(X.sum(0)).ravel().astype(np.float32); lib[lib == 0] = 1
    M = np.zeros((X.shape[1], len(genes)), np.float32)
    have = [j for j, g in enumerate(genes) if g in gi]
    M[:, have] = np.log2(X[[gi[genes[j]] for j in have]].toarray().astype(np.float32) / lib[None, :] * 1e4 + 1).T
    return M, len(have)


def build_cache() -> Path:
    rng = np.random.default_rng(SEED)
    kept, gene_sets, summary = [], [], []
    for cohort, pid, names, X, y in all_patients():
        n1, n0 = int(y.sum()), int((1 - y).sum())
        summary.append({"cohort": cohort, "pid": pid, "n_core": n1, "n_edge": n0})
        print(cohort, pid, n1, n0, flush=True)
        if n1 < MIN_SIDE or n0 < MIN_SIDE:
            continue
        idx = np.concatenate([rng.permutation(np.where(y == v)[0])[:CAP] for v in (1, 0)])
        kept.append((cohort, pid, names, X[:, idx], y[idx])); gene_sets.append(set(names))
        summary[-1]["eligible"] = True
    common = sorted(set.intersection(*gene_sets))
    num, den = np.zeros(len(common)), 0
    for _, _, names, Xs, _ in kept:
        gi = {g: i for i, g in enumerate(names)}
        num += np.asarray((Xs[[gi[g] for g in common]] > 0).sum(1)).ravel(); den += Xs.shape[1]
    genes = [g for g, f in zip(common, num / den) if f >= 0.01]
    arrays = {"genes": np.array(genes, dtype=object)}
    for cohort, pid, names, Xs, ys in kept:
        arrays[f"L|{cohort}|{pid}"] = lognorm(names, Xs, genes)[0].astype(np.float16)
        arrays[f"y|{cohort}|{pid}"] = ys.astype(np.int8)
    OUTD.mkdir(parents=True, exist_ok=True)
    out = OUTD / "cache.npz"
    np.savez(out, **arrays)
    (OUTD / "cache_summary.json").write_text(json.dumps({"n_genes": len(genes), "cap_per_side": CAP, "patients": summary}, indent=2))
    return out


if __name__ == "__main__":
    print(build_cache())
