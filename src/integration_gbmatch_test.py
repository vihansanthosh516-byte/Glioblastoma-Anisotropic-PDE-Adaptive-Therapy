"""One-time Integration test on GBMatch (Klughammer 2018, GSE100351): gene loss (A), repeat MRI size (B), treatment (C).

Rules: paper/integration_gbmatch_rules_2027-01-02.md. Public inputs stay outside the repo (GBMATCH_DIR), because the
public clinical table holds patient initials and birth dates. Nothing per patient except public sample scores is saved.
  GBMATCH_DIR/bins/*.tsv      100 kb read totals per sample (src/integration_gbmatch_bins.sh)
  GBMATCH_DIR/titles.txt      GEO sample titles
  GBMATCH_DIR/meta/           github.com/epigen/GBMatch metadata/sample_annotations (commit 5a46bda)
Modes: --practice shuffles the gene scores between patients first; --final runs the real test once.
"""
import argparse, collections, csv, datetime, glob, json, os, re, subprocess
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "output" / "integration_gbmatch"
RULES = ROOT / "paper" / "integration_gbmatch_rules_2027-01-02.md"
LO, HI, FLANK, QC = 21.5, 22.5, ((15, 20.5), (23.5, 33)), 0.30
N_PERM, N_WIN = 100_000, 1000


def known(x):
    return x.strip().lower() not in ("", "na", "n/a", "nan", "unknown", "?", "-")


def specimen(x):
    return re.sub(r"G1|G2|G3|Z2|[\._\- A-FZ]", "", x.strip().upper())


def gene_scores(d):
    """Per-sample log2 read level at 9p21, noise, and the same score at other places in the genome."""
    bins = collections.defaultdict(dict)
    fs = sorted(glob.glob(str(d / "bins" / "*.tsv")))
    names = [re.sub(r"^GSM\d+_", "", os.path.basename(f))[:-4] for f in fs]
    for i, f in enumerate(fs):
        for line in open(f):
            c, b, n = line.split("\t")
            bins[(int(c[3:]), int(b))][i] = int(n)
    keys = sorted(bins)
    M = np.zeros((len(fs), len(keys)))
    for j, k in enumerate(keys):
        for i, n in bins[k].items():
            M[i, j] = n
    ctl = np.array([n.startswith("ind_11") for n in names])
    deep = M.sum(1) > np.median(M.sum(1))
    F = M / M.sum(1, keepdims=True) * 1e6
    use = np.median(F[deep], 0) > 5
    c, b = (np.array([k[i] for k, u in zip(keys, use) if u]) for i in (0, 1))
    L = np.log2(F[:, use] + 1)
    R = L - np.median(L[deep & ~ctl], 0)
    R -= np.median(R, 1, keepdims=True)
    w = np.where((c == 9) & (b >= round(LO * 10)) & (b < round(HI * 10)))[0]
    fl = (c == 9) & np.any([(b >= a * 10) & (b < z * 10) for a, z in FLANK], 0)
    k = len(w)
    st = np.arange(30, len(c) - k - 30)
    st = st[(c[st - 30] == c[st + k + 29]) & (c[st] != 9)]
    st = st[np.linspace(0, len(st) - 1, N_WIN).astype(int)]
    W = np.stack([R[:, i:i + k].mean(1) - np.median(R[:, i - 30:i + k + 30], 1) for i in st], 1)
    noise = 1.4826 * np.median(np.abs(W - np.median(W, 1, keepdims=True)), 1)
    score = R[:, w].mean(1) - np.median(R[:, fl], 1)
    return names, ctl, score, noise, W, k


def load(d):
    rows = lambda f, s: list(csv.reader(open(d / "meta" / f, encoding="latin-1", newline=""), delimiter=s))
    names, ctl, score, noise, W, k = gene_scores(d)
    surg = {}
    for t in open(d / "titles.txt"):
        a, s = re.search(r"\[(.+?)\]", t), re.search(r"Surg\.(\S+)", t)
        if a and s:
            surg[a[1]] = s[1]
    per = collections.defaultdict(list)          # surgery-1 specimen -> usable samples
    for i, n in enumerate(names):
        if not ctl[i] and noise[i] < QC and surg.get(n) == "1":
            m = re.match(r"\w+?_\d+_(.+)", n)
            per[specimen(re.sub(r"_f.*|_I+$|_R.*", "", m[1]))].append(i)
    c = rows("GBMatch_clinical data_2018_rev.csv", ";")
    ix = {}
    for i, n in enumerate(c[0]):
        ix.setdefault(n.strip(), i)
    m = rows("GBMatch_MR_auto_rev.csv", "\t")
    e, t = m[0].index("Enhancing (mm3)"), m[0].index("Total (mm3)")
    num = lambda x: float(x.replace(",", "."))
    vol = {specimen(r[1]): (num(r[e]), num(r[t])) for r in m[1:] if known(r[1]) and known(r[e]) and known(r[t])}
    im = rows("GBMatch_imaging_04012016.tsv", "\t")
    q = im[0].index("Extentofresection")
    eor = {specimen(r[1]): r[q].strip() for r in im[1:] if len(r) > q and known(r[q])}
    day = lambda x: datetime.datetime.strptime(x.strip(), "%d.%m.%Y")
    flow, P = collections.Counter(), []
    for r in c[1:]:
        g = lambda n: r[ix[n]]
        if not any(map(known, r)) or not (known(g("1st surgery N-No")) and known(g("2nd surgery N-No"))):
            continue
        s1, s2 = specimen(g("1st surgery N-No")), specimen(g("2nd surgery N-No"))
        flow["1 two operations"] += 1
        if g("IDH").strip() != "0":
            continue
        flow["2 IDH wild-type"] += 1
        if s1 not in vol or s2 not in vol:
            continue
        flow["3 MRI size at both"] += 1
        if not (known(g("1st surgery")) and known(g("2nd surgery")) and known(g("NoOfAdjuvantTMZCyclesCompleted"))):
            continue
        flow["4 dates and TMZ cycles"] += 1
        if s1 not in per:
            continue
        flow["5 usable DNA at surgery 1"] += 1
        i = per[s1]
        P.append(dict(score=score[i].mean(), win=W[i].mean(0), nsamp=len(i), e1=vol[s1][0], t1=vol[s1][1], e2=vol[s2][0],
                      t2=vol[s2][1], months=(day(g("2nd surgery")) - day(g("1st surgery"))).days / 30.44,
                      tmz=float(g("NoOfAdjuvantTMZCyclesCompleted")), eor=eor.get(s1, "missing"), rt=g("RTX").strip()))
    return P, dict(flow), k


def rank(x):
    o = np.argsort(np.argsort(x, kind="stable"), kind="stable").astype(float)
    return np.array([o[x == v].mean() for v in x])


def fit(x, y, Z):
    """Partial rank correlation of x and y given covariates Z (columns)."""
    H = np.column_stack([np.ones(len(x)), Z])
    res = lambda v: v - H @ np.linalg.lstsq(H, v, rcond=None)[0]
    a, b = res(rank(x)), res(rank(y))
    return float(a @ b / np.sqrt((a @ a) * (b @ b))), a, b


def test(P, x, out="e", time=True, seed=0, nperm=N_PERM):
    col = lambda n: np.array([p[n] for p in P], float)
    Z = [rank(col(out + "1")), rank(col("tmz"))]
    lv = sorted({p["eor"] for p in P})
    Z += [np.array([p["eor"] == v for p in P], float) for v in lv[1:] if sum(p["eor"] == v for p in P) >= 3]
    if time:
        Z.append(rank(col("months")))
    Z = np.column_stack(Z)
    r, a, b = fit(x, col(out + "2"), Z)
    rng = np.random.default_rng(seed)
    nul = np.concatenate([np.array([rng.permutation(a) for _ in range(5000)]) @ b for _ in range(nperm // 5000)])
    nul /= np.sqrt((a @ a) * (b @ b))
    p = (1 + np.sum(np.abs(nul) >= abs(r) - 1e-12)) / (1 + len(nul))
    df = len(P) - Z.shape[1] - 1
    h = 1.96 / np.sqrt(df - 2)
    return dict(n=len(P), covariates=Z.shape[1], partial_r=r, ci95=[float(np.tanh(np.arctanh(r) + s * h)) for s in (-1, 1)],
                p_two_sided=float(p)), Z


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--practice", action="store_true")
    g.add_argument("--final", action="store_true")
    a = ap.parse_args()
    res_f = OUT / "result.json"
    if a.final:
        if res_f.exists():
            raise SystemExit("already run once; refusing")
        for f in (RULES, Path(__file__).resolve()):
            if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", str(f)], cwd=ROOT).returncode or \
               subprocess.run(["git", "ls-files", "--error-unmatch", str(f)], cwd=ROOT, capture_output=True).returncode:
                raise SystemExit(f"{f.name} is not committed; refusing")
    P, flow, k = load(Path(os.environ["GBMATCH_DIR"]))
    x = np.array([p["score"] for p in P])
    if a.practice:   # break every patient's link between genes and MRI before any number is computed
        o = np.random.default_rng(7).permutation(len(P))
        x = x[o]
        for p, w in zip(P, [P[i]["win"] for i in o]):
            p["win_s"] = w
    wins = np.array([p["win_s" if a.practice else "win"] for p in P])
    main_, Z = test(P, x)
    y = np.array([p["e2"] for p in P])
    rw = np.array([fit(wins[:, j], y, Z)[0] for j in range(wins.shape[1])])
    share = float((rw > main_["partial_r"]).mean())
    ok1, ok2 = bool(main_["p_two_sided"] < 0.05 and main_["partial_r"] < 0), share >= 0.95
    res = dict(mode="practice, scores shuffled" if a.practice else "final", flow=flow, bins_in_window=k,
               samples_used=sum(p["nsamp"] for p in P), resection=dict(collections.Counter(p["eor"] for p in P)),
               radiotherapy=dict(collections.Counter(p["rt"] for p in P)), main=main_,
               share_of_random_places_weaker=share, rule1_link=ok1, rule2_specific=ok2, PASS=ok1 and ok2,
               described_only=dict(total_size=test(P, x, out="t")[0], without_time=test(P, x, time=False)[0]))
    print(json.dumps(res, indent=1))
    if a.final:
        OUT.mkdir(parents=True, exist_ok=True)
        res["commit"] = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        res_f.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
