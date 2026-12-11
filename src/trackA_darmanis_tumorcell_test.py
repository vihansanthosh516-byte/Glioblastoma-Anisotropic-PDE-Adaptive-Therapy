"""Track A: hypoxia program inside neoplastic cells only, core vs periphery (Darmanis GSE84465).
Purity-free by design. Protocol: paper/trackA_darmanis_tumorcell_prereg_LOCKED_2026-12-10.md. One run."""
from __future__ import annotations
import gzip, hashlib, io, json, sys, tarfile
from pathlib import Path
import numpy as np
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "gse84465"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_darmanis_tumorcell" / "result.json"
N_PERM, SEED, ELIG = 10000, 20261210, ("BT_S2", "BT_S4")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def meta():
    ch = {}
    for l in gzip.open(D / "matrix.txt.gz", "rt"):
        if l.startswith("!Sample_geo_accession"):
            ch["gsm"] = [x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
        elif l.startswith("!Sample_characteristics"):
            f = [x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
            ch[f[0].split(":")[0]] = [x.split(": ", 1)[-1] for x in f]
    return {g: (p, t, c) for g, p, t, c in zip(ch["gsm"], ch["patient id"], ch["tissue"], ch["cell type"])}


def strat_auc(s, y, pat, pats):
    num = den = 0.0
    for p in pats:
        m = pat == p
        w = y[m].sum() * (1 - y[m]).sum()
        num += w * roc_auc_score(y[m], s[m]); den += w
    return num / den


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    M = meta()
    genes, cols, info = None, [], []
    with tarfile.open(D / "RAW.tar") as tf:
        for mem in tf.getmembers():
            g = mem.name.split("_")[0]
            if M.get(g, ("", "", ""))[2] != "Neoplastic":
                continue
            txt = gzip.decompress(tf.extractfile(mem).read()).decode().splitlines()[1:]
            names, vals = zip(*[(a.strip('"'), float(b)) for a, b in (x.rsplit(" ", 1) if "\t" not in x else x.split("\t") for x in txt)])
            if genes is None:
                genes = list(names)
            cols.append(np.array(vals)); info.append(M[g])
    keepg = np.array([not n.startswith("__") for n in genes])
    genes = [g for g, k in zip(genes, keepg) if k]
    X = np.array(cols)[:, keepg].T
    L = np.log2(X / np.maximum(X.sum(0), 1) * 1e5 + 1)
    pat = np.array([i[0] for i in info]); y = np.array([1 if i[1] == "Tumor" else 0 for i in info])
    gi = {g: i for i, g in enumerate(genes)}

    def score(gl, signs=None):
        idx = [gi[g] for g in gl if g in gi]
        sg = np.ones(len(idx)) if signs is None else np.array([s for g, s in zip(gl, signs) if g in gi])
        out = np.zeros(len(y))
        for p in np.unique(pat):
            m = pat == p
            S = L[idx][:, m]
            Zp = (S - S.mean(1, keepdims=True)) / np.where(S.std(1, keepdims=True) == 0, 1, S.std(1, keepdims=True))
            out[m] = (Zp * sg[:, None]).mean(0)
        return out, len(idx)

    proxy = json.loads(PROXY.read_text())["genes"]
    hyp, nh = score(proxy)
    rng = np.random.Generator(np.random.PCG64DXSM(SEED))
    em = np.isin(pat, ELIG)
    obs = strat_auc(hyp[em], y[em], pat[em], ELIG)
    groups = [np.where(pat[em] == p)[0] for p in ELIG]
    cnt = 0
    ye = y[em]
    for _ in range(N_PERM):
        yy = ye.copy()
        for g in groups:
            yy[g] = yy[rng.permutation(g)]
        cnt += strat_auc(hyp[em], yy, pat[em], ELIG) >= obs - 1e-12
    p = (1 + cnt) / (1 + N_PERM)
    per = {}
    for P in np.unique(pat):
        m = pat == P
        per[P] = {"n_core": int(y[m].sum()), "n_periph": int((1 - y[m]).sum()),
                  "auc": float(roc_auc_score(y[m], hyp[m])) if 0 < y[m].sum() < m.sum() else None}
    res = {"n_neoplastic": int(len(y)), "hypoxia_genes_used": nh, "per_patient": per,
           "primary": {"stratified_auc": float(obs), "perm_p": p}}
    import trackA_region_transfer as T
    for k, sg in T.load_sigs().items():
        s, _ = score([g for g, _ in sg], [-d for _, d in sg])
        res[k] = {"stratified_auc": float(strat_auc(s[em], y[em], pat[em], ELIG))}
    cc, _ = score(["MKI67", "TOP2A"])
    res["cell_cycle_control"] = {"stratified_auc": float(strat_auc(cc[em], y[em], pat[em], ELIG))}
    both = all(per[P]["auc"] > 0.5 for P in ELIG)
    res["verdict"] = "PASS" if (obs >= 0.60 and p < 0.05 and both) else "FAIL"
    res["input_sha256"] = {"RAW.tar": sha(D / "RAW.tar"), "matrix.txt.gz": sha(D / "matrix.txt.gz")}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True); OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
