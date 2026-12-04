"""Track A post-recurrence survival: recurrence proliferation score + primary->recurrence delta.

DEVELOPMENT, EXPLORATORY. GLASS (cBioPortal difg_glass + difg_glass_2019) is a spent development cohort.
Plan was fixed before seeing outcomes:
  Cohort: IDH-wildtype patients, primary AND first-recurrence sample both in RNA list
          (difg_glass_rna_seq_mrna), POST_RECURRENCE_SURVIVAL_MONTHS + OS_STATUS present (2019 study).
          If deaths < 30: stop, report "not testable".
  Score:  mean z (gene z from training-fold samples only) of Hallmark G2M Checkpoint genes on log2(x+1).
  Models: Cox, L2 penalty 0.1 fixed (lifelines), features standardized with training-fold stats.
          C0 = age + MGMT (+missing flag) + hypermutation at recurrence
          C1 = C0 + recurrence score
          NEW = C0 + recurrence score + delta (recurrence - primary)
  Eval:   repeated stratified (by event) 3-fold CV, 100 repeats, seed 20261204; Harrell C of pooled
          out-of-fold linear predictor per repeat; patient bootstrap (1000, paired) for CIs.
Run:  py -3.14 scripts/trackA/prs_prolif_delta.py
"""
import collections
import json
import math
import sys
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hypermut_data as hd  # noqa: E402

PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = PROJECT_ROOT / "output" / "trackA_prs_prolif_delta_2026-12-04"
CACHE = hd.CACHE_DIR
STATUS = "development, exploratory"
SEED = 20261204
N_REPEATS = 100
N_BOOT = 1000
PENALIZER = 0.1
MIN_DEATHS = 30
G2M_URL = ("https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp"
           "?geneSetName=HALLMARK_G2M_CHECKPOINT&fileType=json")


def get_g2m():
    f = CACHE / "HALLMARK_G2M_CHECKPOINT.json"
    if f.exists() and f.stat().st_size > 0:
        d = json.load(open(f))
    else:
        req = urllib.request.Request(G2M_URL, headers={"User-Agent": "trackA-dev-pipeline"})
        with urllib.request.urlopen(req, timeout=120) as r:
            d = json.load(r)
        json.dump(d, open(f, "w"))
    genes = d["HALLMARK_G2M_CHECKPOINT"]["geneSymbols"]
    assert len(genes) > 100
    return genes


def harrell_c(time, event, risk):
    time, event, risk = map(np.asarray, (time, event, risk))
    ti, tj = time[:, None], time[None, :]
    comp = (ti < tj) & (event[:, None] == 1)
    ri, rj = risk[:, None], risk[None, :]
    conc = ((ri > rj) & comp).sum() + 0.5 * ((ri == rj) & comp).sum()
    n = comp.sum()
    return float(conc / n) if n else float("nan")


def build_cohort():
    samples, sample_pat, pats, p2019 = hd.load_clinical()
    rna = set(hd.cached(f"{hd.RNA_LIST}_sampleids.json", f"/sample-lists/{hd.RNA_LIST}/sample-ids"))
    seq = set(hd.cached(f"{hd.SEQ_LIST}_sampleids.json", f"/sample-lists/{hd.SEQ_LIST}/sample-ids"))
    by_pat = collections.defaultdict(list)
    for sid, pid in sample_pat.items():
        by_pat[pid].append(sid)

    def getv(pid, attr, sids):
        if hd.valid(pats[pid].get(attr)):
            return pats[pid][attr]
        for s in sids:
            if hd.valid(samples[s].get(attr)):
                return samples[s][attr]
        return None

    funnel = collections.OrderedDict()
    for k in ("idhwt_prim_rec", "rna_both", "survival_present", "age_present"):
        funnel[k] = 0
    rows = []
    for pid, sids in sorted(by_pat.items()):
        prim = sorted(s for s in sids if "rimary" in str(samples[s].get("SAMPLE_TYPE") or ""))
        rec = sorted(s for s in sids if "ecurren" in str(samples[s].get("SAMPLE_TYPE") or ""))
        if not prim or not rec:
            continue
        idh = getv(pid, "IDH_STATUS", sids)
        if not (idh and ("wt" in str(idh).lower() or "wildtype" in str(idh).lower())):
            continue
        funnel["idhwt_prim_rec"] += 1
        prim_rna = [s for s in prim if s in rna]
        first_rec = [s for s in rec if "First" in str(samples[s].get("SAMPLE_TYPE")) and s in rna]
        if not prim_rna or not first_rec:
            continue
        funnel["rna_both"] += 1
        p19 = p2019.get(pid, {})
        t, st = p19.get("POST_RECURRENCE_SURVIVAL_MONTHS"), p19.get("OS_STATUS")
        if not (hd.valid(t) and hd.valid(st)):
            continue
        try:
            t = float(t)
        except ValueError:
            continue
        funnel["survival_present"] += 1
        age = p19.get("AGE_AT_DX")
        age_src = "AGE_AT_DX"
        if not hd.valid(age):
            age = pats[pid].get("AGE")
            age_src = "AGE (original study, fallback)"
        if not hd.valid(age):
            continue
        funnel["age_present"] += 1
        # hypermutation label at recurrence: same rule as hypermut_data.py
        rec_seq = [s for s in rec if s in seq]
        mcs = []
        for s in rec_seq:
            v = samples[s].get("MUTATION_COUNT")
            if hd.valid(v):
                try:
                    mcs.append(float(v))
                except ValueError:
                    pass
        max_mc = max(mcs) if mcs else None
        hm, src = hd.hypermut_label(p19.get("HYPERMUTATION_STATUS"), max_mc)
        mg = hd.parse_mgmt(getv(pid, "MGMT_METHYLATION", sids))
        rows.append(dict(patient_id=pid, prim=prim_rna[0], rec=first_rec[0], time=t,
                         event=int("DECEASED" in str(st).upper()), age=float(age), age_src=age_src,
                         mgmt=0.0 if mg is None else float(mg), mgmt_missing=int(mg is None),
                         hypermut=0.0 if hm is None else float(hm), hypermut_unknown=int(hm is None),
                         hypermut_src=src))
    return pd.DataFrame(rows), dict(funnel)


def fetch_expr(df, genes):
    allg = sorted(set(genes))
    gf = hd.cached("genes_fetch_g2m.json", "/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", allg)
    sym2ent = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in gf}
    ent2sym = {v: k for k, v in sym2ent.items()}
    sids = sorted(set(df.prim) | set(df.rec))
    data = hd.cached("rna_g2m_prim_rec_fetch.json",
                     f"/molecular-profiles/{hd.RNA_PROFILE}/molecular-data/fetch",
                     {"entrezGeneIds": sorted(sym2ent.values()), "sampleIds": sids})
    ex = {}
    for r in data:
        try:
            ex[(r["sampleId"], ent2sym[r["entrezGeneId"]])] = math.log2(float(r["value"]) + 1.0)
        except (TypeError, ValueError, KeyError):
            pass
    present = sorted({g for (_, g) in ex})
    mat = pd.DataFrame(index=sids, columns=present, dtype=float)
    for (s, g), v in ex.items():
        mat.loc[s, g] = v
    return mat, sorted(set(allg) - set(sym2ent))


def fit_predict(train, test, feats, expr_cols, expr):
    """Return linear predictor (log partial hazard) for test rows."""
    from lifelines import CoxPHFitter
    # gene z from training-fold samples only (prim + rec of training patients)
    tr_s = list(train.prim) + list(train.rec)
    X = expr.loc[tr_s, expr_cols]
    mu, sd = X.mean(), X.std(ddof=0).replace(0, np.nan)

    def score(sids):
        z = (expr.loc[sids, expr_cols] - mu) / sd
        return z.mean(axis=1, skipna=True).to_numpy()

    def mk(d):
        out = pd.DataFrame(index=d.index)
        out["age"], out["mgmt"], out["mgmt_missing"], out["hypermut"] = d.age, d.mgmt, d.mgmt_missing, d.hypermut
        rs, ps = score(list(d.rec)), score(list(d.prim))
        out["rec_score"] = rs
        out["delta"] = rs - ps
        return out

    ftr, fte = mk(train), mk(test)
    for c in ("age", "rec_score", "delta"):
        m, s = ftr[c].mean(), ftr[c].std(ddof=0)
        s = s if s > 0 else 1.0
        ftr[c], fte[c] = (ftr[c] - m) / s, (fte[c] - m) / s
    ftr = ftr[feats].copy()
    fte = fte[feats].copy()
    # drop constant columns in this fold (e.g. no missing-MGMT in train), coef would be 0 anyway
    keep = [c for c in feats if ftr[c].std(ddof=0) > 0]
    ftr["time"], ftr["event"] = train.time.to_numpy(), train.event.to_numpy()
    cph = CoxPHFitter(penalizer=PENALIZER, l1_ratio=0.0)
    cph.fit(ftr[keep + ["time", "event"]], duration_col="time", event_col="event")
    beta = cph.params_[keep].to_numpy()
    return fte[keep].to_numpy() @ beta


def main():
    warnings.filterwarnings("ignore")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df, funnel = build_cohort()
    n, deaths = len(df), int(df.event.sum())
    print(f"cohort n={n} deaths={deaths} funnel={funnel}")
    metrics = dict(status=STATUS, plan_fixed_before_outcomes=True, n=n, deaths=deaths, funnel=funnel,
                   seed=SEED, n_repeats=N_REPEATS, n_boot=N_BOOT, penalizer=PENALIZER)
    if deaths < MIN_DEATHS:
        metrics["verdict"] = "not testable (deaths < 30)"
        json.dump(metrics, open(OUT_DIR / "metrics.json", "w"), indent=1)
        (OUT_DIR / "results.md").write_text(
            f"# Proliferation delta, post-recurrence survival ({STATUS})\n\nn={n}, deaths={deaths} < {MIN_DEATHS}: not testable.\n")
        print("not testable")
        return

    genes = get_g2m()
    expr, unresolved = fetch_expr(df, genes)
    expr_cols = [g for g in genes if g in expr.columns]
    # require both samples to have expression for >=50% of genes
    cover = lambda s: expr.loc[s, expr_cols].notna().mean()
    ok = [(cover(p) >= 0.5 and cover(r) >= 0.5) for p, r in zip(df.prim, df.rec)]
    metrics["n_dropped_no_expression"] = int(len(ok) - sum(ok))
    df = df[ok].reset_index(drop=True)
    n, deaths = len(df), int(df.event.sum())
    metrics.update(n=n, deaths=deaths, g2m_genes_requested=len(genes), g2m_genes_in_profile=len(expr_cols),
                   g2m_unresolved=unresolved)
    print(f"after expression filter n={n} deaths={deaths}, genes {len(expr_cols)}/{len(genes)}")
    if deaths < MIN_DEATHS:
        metrics["verdict"] = "not testable (deaths < 30)"
        json.dump(metrics, open(OUT_DIR / "metrics.json", "w"), indent=1)
        (OUT_DIR / "results.md").write_text(
            f"# Proliferation delta, post-recurrence survival ({STATUS})\n\nn={n}, deaths={deaths} < {MIN_DEATHS}: not testable.\n")
        return

    metrics["cohort_desc"] = dict(
        median_post_rec_survival_months=float(df.time.median()), median_age=float(df.age.median()),
        mgmt_methylated=int(((df.mgmt == 1) & (df.mgmt_missing == 0)).sum()),
        mgmt_unmethylated=int(((df.mgmt == 0) & (df.mgmt_missing == 0)).sum()),
        mgmt_missing=int(df.mgmt_missing.sum()), hypermut_1=int(df.hypermut.sum()),
        hypermut_unknown_set_0=int(df.hypermut_unknown.sum()),
        age_fallback_used=int((df.age_src != "AGE_AT_DX").sum()),
        n_time_zero=int((df.time <= 0).sum()))
    df.drop(columns=["prim", "rec"]).to_csv(OUT_DIR / "cohort.tsv", sep="\t", index=False)

    models = {
        "C0": ["age", "mgmt", "mgmt_missing", "hypermut"],
        "C1": ["age", "mgmt", "mgmt_missing", "hypermut", "rec_score"],
        "NEW": ["age", "mgmt", "mgmt_missing", "hypermut", "rec_score", "delta"],
    }
    t, e = df.time.to_numpy(), df.event.to_numpy()
    oof = {m: np.zeros((N_REPEATS, n)) for m in models}
    cs = {m: [] for m in models}
    n_fail = 0
    for rep in range(N_REPEATS):
        skf = StratifiedKFold(n_splits=3, shuffle=True, random_state=SEED + rep)
        for tr, te in skf.split(np.zeros(n), e):
            for m, feats in models.items():
                try:
                    p = fit_predict(df.iloc[tr], df.iloc[te], feats, expr_cols, expr)
                except Exception:
                    n_fail += 1
                    p = np.zeros(len(te))
                oof[m][rep, te] = p
        for m in models:
            cs[m].append(harrell_c(t, e, oof[m][rep]))
    metrics["n_fit_failures"] = n_fail
    metrics["cv_c_index"] = {m: dict(mean=float(np.mean(v)), sd_over_repeats=float(np.std(v)))
                             for m, v in cs.items()}
    metrics["cv_c_diff_mean_over_repeats"] = {
        "NEW-C0": float(np.mean(np.array(cs["NEW"]) - np.array(cs["C0"]))),
        "NEW-C1": float(np.mean(np.array(cs["NEW"]) - np.array(cs["C1"]))),
        "C1-C0": float(np.mean(np.array(cs["C1"]) - np.array(cs["C0"])))}
    metrics["repeat_fraction_NEW_gt_C1"] = float(np.mean(np.array(cs["NEW"]) > np.array(cs["C1"])))

    # paired patient bootstrap on repeat-averaged OOF risk
    avg = {m: oof[m].mean(axis=0) for m in models}
    metrics["c_index_avg_oof_risk"] = {m: harrell_c(t, e, avg[m]) for m in models}
    rng = np.random.default_rng(SEED)
    boots = {m: [] for m in models}
    bd = {"NEW-C0": [], "NEW-C1": [], "C1-C0": []}
    for _ in range(N_BOOT):
        idx = rng.integers(0, n, n)
        if e[idx].sum() == 0:
            continue
        c = {m: harrell_c(t[idx], e[idx], avg[m][idx]) for m in models}
        for m in models:
            boots[m].append(c[m])
        bd["NEW-C0"].append(c["NEW"] - c["C0"])
        bd["NEW-C1"].append(c["NEW"] - c["C1"])
        bd["C1-C0"].append(c["C1"] - c["C0"])
    ci = lambda v: [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))]
    metrics["bootstrap_95ci_c_avg_oof_risk"] = {m: ci(v) for m, v in boots.items()}
    metrics["bootstrap_95ci_diff"] = {k: ci(v) for k, v in bd.items()}
    metrics["bootstrap_diff_point_avg_oof"] = {
        "NEW-C0": metrics["c_index_avg_oof_risk"]["NEW"] - metrics["c_index_avg_oof_risk"]["C0"],
        "NEW-C1": metrics["c_index_avg_oof_risk"]["NEW"] - metrics["c_index_avg_oof_risk"]["C1"],
        "C1-C0": metrics["c_index_avg_oof_risk"]["C1"] - metrics["c_index_avg_oof_risk"]["C0"]}
    new_c1 = metrics["bootstrap_95ci_diff"]["NEW-C1"]
    beats = metrics["cv_c_diff_mean_over_repeats"]["NEW-C1"] > 0 and new_c1[0] > 0
    metrics["verdict"] = ("NEW beats C1 (CI excludes 0), still development/exploratory" if beats else
                          "NEW does not beat C1 (CI includes 0 or point diff <= 0)")
    json.dump(metrics, open(OUT_DIR / "metrics.json", "w"), indent=1)

    cc, bc, bdf, cd = metrics["cv_c_index"], metrics["bootstrap_95ci_c_avg_oof_risk"], metrics["bootstrap_95ci_diff"], metrics["cv_c_diff_mean_over_repeats"]
    md = [f"# Recurrence proliferation + delta, post-recurrence survival ({STATUS})", "",
          "GLASS is a spent development cohort. Plan fixed before outcomes; nothing here is confirmatory.", "",
          f"Cohort: n={n}, deaths={deaths} (IDH-wildtype, primary + first recurrence RNA, 2019-study survival). "
          f"Funnel: {funnel}. Median post-recurrence survival {metrics['cohort_desc']['median_post_rec_survival_months']:.1f} mo.",
          f"G2M genes in profile: {len(expr_cols)}/{len(genes)}. Cox L2={PENALIZER}, 3-fold x {N_REPEATS} repeats, seed {SEED}.", "",
          "| Model | CV C (mean over repeats) | C of repeat-averaged OOF risk [boot 95% CI] |", "|---|---|---|"]
    for m in models:
        md.append(f"| {m} | {cc[m]['mean']:.3f} | {metrics['c_index_avg_oof_risk'][m]:.3f} [{bc[m][0]:.3f}, {bc[m][1]:.3f}] |")
    md += ["", "| Difference | CV mean | bootstrap point (avg OOF) | boot 95% CI |", "|---|---|---|---|"]
    for k in ("C1-C0", "NEW-C0", "NEW-C1"):
        md.append(f"| {k} | {cd[k]:+.3f} | {metrics['bootstrap_diff_point_avg_oof'][k]:+.3f} | [{bdf[k][0]:+.3f}, {bdf[k][1]:+.3f}] |")
    md += ["", f"Fraction of repeats with NEW > C1: {metrics['repeat_fraction_NEW_gt_C1']:.2f}.", "",
           f"Verdict: {metrics['verdict']}.", "",
           "Weakest points: small cohort; hypermutation label partly from a mutation-count gap rule; MGMT missing set to 0 + flag; "
           "bootstrap CI is on repeat-averaged OOF risk (resamples patients, not refits); score z-genes from training folds only; "
           f"fit failures: {n_fail}. Not independent validation."]
    (OUT_DIR / "results.md").write_text("\n".join(md) + "\n")
    print(json.dumps({k: metrics[k] for k in ("n", "deaths", "cv_c_index", "c_index_avg_oof_risk",
                                              "bootstrap_95ci_diff", "cv_c_diff_mean_over_repeats", "verdict")}, indent=1))


if __name__ == "__main__":
    main()
