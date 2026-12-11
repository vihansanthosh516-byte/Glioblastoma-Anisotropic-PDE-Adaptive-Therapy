"""Track A: hypoxia program in malignant nuclei (CNV 7+/10- call), TC vs PT, Wu et al. Dev Cell 2025 (GSE274986 multiome).
Protocol: paper/trackA_wu2025_tumorcell_prereg_LOCKED_2026-12-10.md. One run; refuses to overwrite."""
from __future__ import annotations
import gzip, hashlib, json, re, sys
from pathlib import Path
import numpy as np
import scipy.io, scipy.sparse as sp
from scipy.stats import binomtest, spearmanr
from sklearn.metrics import roc_auc_score
from sklearn.mixture import GaussianMixture

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data" / "external" / "gse274986"
GPL = ROOT / "data" / "external" / "gse116520" / "GPL10558.annot.gz"
PROXY = ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json"
OUT = ROOT / "output" / "trackA_wu2025_tumorcell" / "result.json"
LAB = {"6419": {"A": "PT", "B": "PT", "C": "TC", "D": "TC"},
       "6425": {"A": "PT", "C": "TE", "D": "TE", "E": "TC", "F": "PT", "G": "PT"},
       "6467": {"A": "PT", "B": "PT", "C": "PT", "D": "TC", "E": "TC", "F": "PT"},
       "6509": {"A": "PT", "B": "TE", "C": "TC", "D": "TC", "E": "PT"},
       "6514": {"A": "TE", "B": "TC", "C": "TC", "D": "PT"}}
RANK = {"TC": 2, "TE": 1, "PT": 0}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def chrom_map():
    m = {}
    with gzip.open(GPL, "rt", encoding="utf-8", errors="replace") as fh:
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


def load(pid, s):
    pre = next(D.glob(f"GSM*_{pid}_{s}_features.tsv.gz")).name.replace("_features.tsv.gz", "")
    with gzip.open(D / f"{pre}_features.tsv.gz", "rt") as fh:
        feats = [l.rstrip("\n").split("\t") for l in fh]
    with gzip.open(D / f"{pre}_matrix.mtx.gz", "rb") as fh:
        X = sp.csr_matrix(scipy.io.mmread(fh))
    ge = np.array([len(f) < 3 or f[2] == "Gene Expression" for f in feats])
    return [f[1] for f, k in zip(feats, ge) if k], sp.csc_matrix(X[ge]), pre


def auc(y, s):
    return float(roc_auc_score(y, s)) if 0 < y.sum() < len(y) else None


def main():
    if OUT.exists():
        print("refusing to overwrite", OUT); return 1
    chm = chrom_map()
    proxy = json.loads(PROXY.read_text())["genes"]
    import trackA_region_transfer as T
    sigs = T.load_sigs()
    res, store, files = {"patients": {}}, {}, []
    for pid, labs in LAB.items():
        mats, regs, names0 = [], [], None
        for s, r in labs.items():
            names, X, pre = load(pid, s); files.append(pre)
            if names0 is None:
                names0 = names
            assert names == names0
            mats.append(X); regs += [r] * X.shape[1]
        X = sp.hstack(mats).tocsc(); reg = np.array(regs)
        lib = np.asarray(X.sum(0)).ravel(); ok = lib >= 500
        X, reg, lib = X[:, ok], reg[ok], lib[ok]
        seen, rows, names = set(), [], []
        for i, n in enumerate(names0):
            if n not in seen:
                seen.add(n); rows.append(i); names.append(n)
        X = X[rows]
        det = np.asarray((X > 0).mean(1)).ravel() >= 0.10
        gn = [n for n, k in zip(names, det) if k]
        L = np.log2(X[det].toarray().astype(np.float32) / lib[None, :].astype(np.float32) * 1e4 + 1)
        mu = L.mean(1, keepdims=True); sd = L.std(1, keepdims=True); sd[sd == 0] = 1
        c7 = [i for i, g in enumerate(gn) if chm.get(g) == "7"]; c10 = [i for i, g in enumerate(gn) if chm.get(g) == "10"]
        cnv = ((L[c7] - mu[c7]) / sd[c7]).mean(0) - ((L[c10] - mu[c10]) / sd[c10]).mean(0)
        gm = GaussianMixture(2, random_state=0).fit(cnv[:, None])
        hi = int(np.argmax(gm.means_.ravel())); sep = float(abs(np.diff(gm.means_.ravel())[0]))
        mal = gm.predict_proba(cnv[:, None])[:, hi] >= 0.95
        info = {"nuclei": int(len(reg)), "mixture_sep": sep, "chr7_genes": len(c7), "chr10_genes": len(c10)}
        for r in ("TC", "TE", "PT"):
            if (reg == r).any():
                info[f"malignant_frac_{r}"] = float(mal[reg == r].mean()); info[f"n_mal_{r}"] = int(mal[reg == r].sum())
        if sep < 0.1:
            info["excluded"] = "no 7+/10- separation"; res["patients"][pid] = info; continue
        gi = {g: i for i, g in enumerate(gn)}
        Lm = L[:, mal]; Zm = (Lm - Lm.mean(1, keepdims=True)) / np.where(Lm.std(1, keepdims=True) == 0, 1, Lm.std(1, keepdims=True))
        rm = reg[mal]
        hyp = Zm[[gi[g] for g in proxy if g in gi]].mean(0)
        oth = {k: -np.mean([Zm[gi[g]] * d for g, d in sg if g in gi], axis=0) for k, sg in sigs.items()}
        cc = [gi[g] for g in ("MKI67", "TOP2A") if g in gi]
        oth["cell_cycle"] = Zm[cc].mean(0) if cc else np.zeros(mal.sum())
        for a, b in (("TC", "PT"), ("TC", "TE"), ("TE", "PT")):
            m = np.isin(rm, [a, b])
            if (rm == a).sum() >= 20 and (rm == b).sum() >= 20:
                info[f"hypoxia_auc_{a}_vs_{b}"] = auc((rm[m] == a).astype(int), hyp[m])
        info["hypoxia_spearman_region_rank"] = float(spearmanr([RANK[x] for x in rm], hyp).statistic)
        m = np.isin(rm, ["TC", "PT"]); y = (rm[m] == "TC").astype(int)
        store[pid] = (y, hyp[m], {k: v[m] for k, v in oth.items()})
        res["patients"][pid] = info
    elig = [p for p in store if res["patients"][p].get("n_mal_TC", 0) >= 20 and res["patients"][p].get("n_mal_PT", 0) >= 20]
    aucs = {p: auc(*store[p][:2]) for p in elig}
    n_pos = sum(a > 0.5 for a in aucs.values())
    sign_p = float(binomtest(n_pos, len(elig), 0.5, alternative="greater").pvalue) if elig else 1.0

    def strat(key):
        num = den = 0.0
        for p in elig:
            y, h, o = store[p]; s = h if key == "hypoxia" else o[key]
            w = y.sum() * (1 - y).sum(); num += w * roc_auc_score(y, s); den += w
        return float(num / den)

    res["primary"] = {"eligible": elig, "per_patient_auc_TC_vs_PT": aucs, "n_pos": n_pos, "sign_test_p": sign_p,
                      "stratified_auc": strat("hypoxia") if elig else None}
    for k in ("bastola", "saadawy", "cell_cycle"):
        if elig:
            res[f"{k}_stratified_auc"] = strat(k)
    res["verdict"] = "PASS" if (len(elig) >= 5 and n_pos == len(elig) and sign_p < 0.05
                                and res["primary"]["stratified_auc"] >= 0.60) else "FAIL"
    res["input_sha256"] = {f"{p}_matrix.mtx.gz": sha(D / f"{p}_matrix.mtx.gz") for p in files}
    res["code_sha256"] = sha(__file__)
    OUT.parent.mkdir(parents=True, exist_ok=True); OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "input_sha256"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
