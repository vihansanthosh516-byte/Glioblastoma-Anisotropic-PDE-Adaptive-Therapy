"""Track C loop 4, post-lock analysis (plan sections 6-9): C1 caller effect on the HR, C2 ASCAT3 HR,
PH check with average-HR fallback, MGMT tipping point, selection-sensitivity estimands, and the
caller-uncertainty HR range. Runs ONCE.

Real mode refuses to run unless the lock gate passes (trackC_cdkn2a_common.check_lock: lock file with an
OSF/AsPredicted REGISTRATION_URL and timestamp, matching code/JSON hashes, git tag trackC-prereg-loop4),
and refuses to overwrite output/trackC_postlock_loop4/. No outcome column is read before that check.

Synthetic mode simulates a TCGA-like cohort with a known HR and runs every step end to end:
  python -W ignore src/trackC_cdkn2a_analysis.py --synthetic [--seed 1] [--B 2000] [--workers 8]
Real mode (after lock only):
  python -W ignore src/trackC_cdkn2a_analysis.py --real
"""
from __future__ import annotations

import argparse
import json
import math
import time as _time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import trackC_cdkn2a_cohort as K
import trackC_cdkn2a_common as C
import trackC_cdkn2a_precision_gate as G
import trackC_cdkn2a_stats as S


@dataclass
class Config:
    B: int = C.B_BOOT
    m: int = C.M_IMPUTE
    cycles: int = C.MICE_CYCLES
    seed: int = C.SEED
    deltas: tuple = C.TIPPING_DELTAS
    agreement_draws: int = C.AGREEMENT_DRAWS
    gate_n_sim: int = C.GATE_N_SIM
    workers: int = 1
    ridge: float = 1.0

    @staticmethod
    def frozen() -> "Config":
        return Config()


# =============================================================================================
# Data preparation
# =============================================================================================


def endpoint_frame(pop: pd.DataFrame, ep: str, landmark) -> pd.DataFrame:
    """Rows with a usable outcome; if landmark is set, keep those event-free and under follow-up at the
    landmark and measure time from it (delayed entry at the landmark gives the same partial likelihood)."""
    d = pop.copy()
    d["time"] = pd.to_numeric(d[f"{ep}_time"], errors="coerce")
    d["event"] = pd.to_numeric(d[f"{ep}_event"], errors="coerce")
    d = d[d["time"].notna() & d["event"].notna() & (d["time"] >= 0)]
    if landmark is not None:
        d = d[d["time"] > landmark].copy()
        d["time"] = d["time"] - landmark
    d["event"] = d["event"].astype(bool)
    return d.reset_index(drop=True)


def model_covariates(pop: pd.DataFrame) -> list:
    """age, MGMT, KPS; KPS dropped if > 40% missing in the pre-landmark main cohort (plan s6)."""
    covs = ["age", "mgmt"]
    if pop["kps80"].isna().mean() <= C.KPS_MAX_MISSING:
        covs.append("kps80")
    return covs


def _aux_matrix(d: pd.DataFrame, ep_time, ep_event) -> np.ndarray:
    cols = []
    for lab in ("lab_ascat3", "lab_absolute", "lab_gistic"):
        v = d[lab].to_numpy(float)
        miss = np.isnan(v)
        cols.append(np.where(miss, 0.0, v))
        if miss.any() and not miss.all():
            cols.append(miss.astype(float))
    cl = d["cluster"].astype(str).to_numpy()
    levels = sorted(set(cl))
    for lv in levels[1:]:
        cols.append((cl == lv).astype(float))
    cols.append(np.asarray(ep_event, float))
    cols.append(S.nelson_aalen_at(ep_time, ep_event))
    return np.column_stack(cols)


def impute(d: pd.DataFrame, covs: list, cfg: Config, rng, mgmt_delta: float = 0.0) -> list:
    """MICE m sets for the covariates (labels are never imputed). Imputation model: all three caller
    labels (+ missing indicators), TSS cluster dummies, event indicator, Nelson-Aalen H(t)."""
    t = d["time"].to_numpy(float)
    e = d["event"].to_numpy(bool)
    aux = _aux_matrix(d, t, e)
    data = {c: d[c].to_numpy(float) for c in covs}
    kinds = {c: ("continuous" if c == "age" else "binary") for c in covs}
    return S.mice_impute(data, kinds, aux, cfg.m, rng, cycles=cfg.cycles, ridge=cfg.ridge, mgmt_delta=mgmt_delta)


def _design(label: np.ndarray, imp: dict, covs: list) -> np.ndarray:
    cols = [label]
    for c in covs:
        v = imp[c]
        cols.append(v - np.mean(v) if c == "age" else v)
    return np.column_stack(cols)


def _fit(estimator: str, t, e, X):
    if estimator == "firth":
        return S.cox_fit(t, e, X, firth=True)
    if estimator == "ahr":
        return S.average_hr_fit(t, e, X)
    raise ValueError(estimator)


def estimate_once(d: pd.DataFrame, covs: list, estimator: str, alt_labels: list, cfg: Config, rng,
                  mgmt_delta: float = 0.0, want_c1: bool = True) -> dict:
    """One dataset (full data or one bootstrap resample): MICE -> fit per imputation -> Rubin pooling.
    Returns pooled C2 log HR (+ Rubin variance) and pooled Delta_a for each alternative label."""
    imps = impute(d, covs, cfg, rng, mgmt_delta)
    t = d["time"].to_numpy(float)
    e = d["event"].to_numpy(bool)
    asc = d["lab_ascat3"].to_numpy(float)
    c2_b, c2_v, nonconv = [], [], 0
    c1 = {a: [] for a in alt_labels}
    for imp in imps:
        f = _fit(estimator, t, e, _design(asc, imp, covs))
        nonconv += int(not f.converged)
        c2_b.append(f.beta[0])
        c2_v.append(f.cov[0, 0])
        if not want_c1:
            continue
        for a in alt_labels:
            alt = d[f"lab_{a}"].to_numpy(float)
            mk = ~np.isnan(alt)
            sub = {k: v[mk] for k, v in imp.items()}
            fr = _fit(estimator, t[mk], e[mk], _design(asc[mk], sub, covs))
            fa = _fit(estimator, t[mk], e[mk], _design(alt[mk], sub, covs))
            nonconv += int(not fr.converged) + int(not fa.converged)
            c1[a].append(fa.beta[0] - fr.beta[0])
    pooled = S.rubin_pool(c2_b, c2_v) if len(c2_b) > 1 else {"est": c2_b[0], "se": math.sqrt(c2_v[0])}
    return {"c2_loghr": float(np.mean(c2_b)), "c2_rubin": pooled,
            "c1_delta": {a: float(np.mean(v)) for a, v in c1.items() if v}, "nonconverged_fits": nonconv}


# =============================================================================================
# Bootstrap (parallel, reproducible per resample)
# =============================================================================================
_W = {}


def _init_worker(payload):
    _W.clear()
    _W.update(payload)


def _boot_one(b: int) -> dict:
    cfg: Config = _W["cfg"]
    out = {"b": b, "ep": {}}
    for ei, ep in enumerate(C.ENDPOINTS):
        d = _W["data"][ep]
        idx = S.cluster_bootstrap_indices(d["cluster"].to_numpy(), np.random.default_rng([cfg.seed, b, ei, 0]),
                                          _W["unit"])
        db = d.iloc[idx].reset_index(drop=True)
        rec = {"c2_by_delta": {}, "c1": {}, "fail": None}
        try:
            grid = cfg.deltas if _W["mgmt_missing"] else (0.0,)
            for di, delta in enumerate(grid):
                r = estimate_once(db, _W["covs"], _W["estimator"][ep], _W["c1_labels"] if delta == 0.0 else [],
                                  cfg, np.random.default_rng([cfg.seed, b, ei, 1, di]), mgmt_delta=delta,
                                  want_c1=(delta == 0.0))
                rec["c2_by_delta"][float(delta)] = r["c2_loghr"]
                rec["nonconverged"] = rec.get("nonconverged", 0) + r["nonconverged_fits"]
                if delta == 0.0:
                    rec["c1"] = r["c1_delta"]
        except (ValueError, np.linalg.LinAlgError) as ex:       # no redraw: the resample is recorded as failed
            rec["fail"] = f"{type(ex).__name__}: {ex}"
        out["ep"][ep] = rec
    return out


def run_bootstrap(payload: dict, cfg: Config) -> list:
    if cfg.workers <= 1:
        _init_worker(payload)
        return [_boot_one(b) for b in range(cfg.B)]
    with ProcessPoolExecutor(max_workers=cfg.workers, initializer=_init_worker, initargs=(payload,)) as ex:
        return list(ex.map(_boot_one, range(cfg.B), chunksize=max(1, cfg.B // (cfg.workers * 8))))


# =============================================================================================
# Analysis
# =============================================================================================


def ph_check(d: pd.DataFrame, covs, alt_labels, cfg: Config, ep_index: int) -> dict:
    """Schoenfeld global test (Firth fit) on each full-data imputation, for the ASCAT3 model and each
    alternative-label model on S_a; the median p over imputations is compared with 0.05."""
    imps = impute(d, covs, cfg, np.random.default_rng([cfg.seed, 9, ep_index]))
    t = d["time"].to_numpy(float)
    e = d["event"].to_numpy(bool)
    res = {}
    models = [("ascat3", np.ones(len(d), bool), "lab_ascat3")]
    models += [(a, d[f"lab_{a}"].notna().to_numpy(), f"lab_{a}") for a in alt_labels]
    for name, mk, col in models:
        ps = []
        for imp in imps:
            X = _design(d[col].to_numpy(float)[mk], {k: v[mk] for k, v in imp.items()}, covs)
            f = S.cox_fit(t[mk], e[mk], X, firth=True)
            ps.append(S.schoenfeld_global_test(t[mk], e[mk], X, f.beta, f.cov)["p"])
        res[name] = {"p_by_imputation": ps, "median_p": float(np.nanmedian(ps))}
    fail = any(v["median_p"] < C.ALPHA for v in res.values())
    return {"models": res, "ph_failure": fail, "estimator": "ahr" if fail else "firth"}


def c1_inference(full: dict, boots: list, hyps: list, margin_main: float, margin_sens: float) -> dict:
    """hyps: list of (label, endpoint) that passed the gate. Holm over the k estimable hypotheses."""
    rows = []
    for a, ep in hyps:
        draws = np.array([bt["ep"][ep]["c1"].get(a, np.nan) if bt["ep"][ep]["fail"] is None else np.nan
                          for bt in boots], float)
        rows.append({"label": a, "endpoint": ep, "delta_hat": full[ep]["c1_delta"][a], "draws": draws,
                     "n_finite_draws": int(np.isfinite(draws).sum()),
                     "p_two_sided": S.bootstrap_p_two_sided(draws),
                     "p_tost": S.bootstrap_tost_p(draws, margin_main),
                     "p_tost_sens": S.bootstrap_tost_p(draws, margin_sens)})
    out = []
    if rows:
        h = S.holm([r["p_two_sided"] for r in rows])
        ht = S.holm([r["p_tost"] for r in rows])
        hts = S.holm([r["p_tost_sens"] for r in rows])
        for i, r in enumerate(rows):
            ci = S.percentile_ci(r["draws"], h["ci_alpha"][i])
            rec = {k: v for k, v in r.items() if k != "draws"}
            rec.update({"holm_p": float(h["adjusted"][i]), "holm_rank": int(h["rank"][i]),
                        "simultaneous_ci_level": 1 - float(h["ci_alpha"][i]), "simultaneous_ci_logratio": ci,
                        "simultaneous_ci_hr_ratio": [math.exp(x) for x in ci] if all(np.isfinite(ci)) else None,
                        "holm_tost_p": float(ht["adjusted"][i]), "holm_tost_p_sens": float(hts["adjusted"][i]),
                        "decision_margin_0.223": S.c1_decision(True, h["adjusted"][i], r["delta_hat"],
                                                               ht["adjusted"][i], margin_main),
                        "decision_margin_0.105": S.c1_decision(True, h["adjusted"][i], r["delta_hat"],
                                                               hts["adjusted"][i], margin_sens)})
            out.append(rec)
    return {"k_hypotheses": len(rows), "hypotheses": out,
            "all_equivalent_0.223": bool(out) and all(o["decision_margin_0.223"] == "equivalent" for o in out)}


def caller_uncertainty_range(d: pd.DataFrame, covs, estimator, table: C.Table2x2, imps: list, alt: str,
                             cfg: Config, ep_index: int, alt_index: int) -> dict:
    """Plan s6 agreement analysis: Beta(a+1, b+1) on positive and negative agreement with the 2x2 counts
    halved; each draw relabels discordant patients and refits C2. Descriptive range, not a correction.
    p_pos ~ Beta(n11/2+1, n10/2+1): an ASCAT3-deleted / other-not patient keeps 'deleted' w.p. p_pos.
    p_neg ~ Beta(n00/2+1, n01/2+1): an ASCAT3-not / other-deleted patient keeps 'not deleted' w.p. p_neg."""
    f = C.AGREEMENT_ESS_FACTOR
    rng = np.random.default_rng([cfg.seed, 7, ep_index, alt_index])
    asc = d["lab_ascat3"].to_numpy(float)
    oth = d[f"lab_{alt}"].to_numpy(float)
    dis_pos = (asc == 1) & (oth == 0)
    dis_neg = (asc == 0) & (oth == 1)
    t = d["time"].to_numpy(float)
    e = d["event"].to_numpy(bool)
    hrs = []
    for j in range(cfg.agreement_draws):
        p_pos = rng.beta(table.n11 * f + 1, table.n10 * f + 1)
        p_neg = rng.beta(table.n00 * f + 1, table.n01 * f + 1)
        lab = asc.copy()
        lab[dis_pos] = (rng.random(dis_pos.sum()) < p_pos).astype(float)
        lab[dis_neg] = (rng.random(dis_neg.sum()) >= p_neg).astype(float)
        fit = _fit(estimator, t, e, _design(lab, imps[j % len(imps)], covs))
        hrs.append(math.exp(fit.beta[0]))
    return {"n_discordant_in_set": int(dis_pos.sum() + dis_neg.sum()), "draws": cfg.agreement_draws,
            "hr_range_2.5_97.5": [float(np.quantile(hrs, 0.025)), float(np.quantile(hrs, 0.975))],
            "hr_median": float(np.median(hrs)),
            "label": "HR range under caller uncertainty (descriptive, not a correction)"}


def full_estimate(d, covs, estimator, alt_labels, cfg, tag) -> dict:
    return estimate_once(d, covs, estimator, alt_labels, cfg, np.random.default_rng([cfg.seed, 8, tag]))


def analyse(df: pd.DataFrame, cfg: Config, gate: dict, mode: str, log=print) -> dict:
    """df: patient-level frame with labels, covariates, flags and OS/PFI time+event columns."""
    t0 = _time.time()
    main = df[K.main_cohort_mask(df)].copy()
    allc = df[K.all_comers_mask(df)].copy()
    covs = model_covariates(main)
    main["cluster"] = C.merge_small_sites(main["tss"])
    allc["cluster"] = C.merge_small_sites(allc["tss"])
    clus = C.cluster_summary(main["tss"])
    unit = clus["bootstrap_unit"]
    tables = {a: C.table_from_labels(main["lab_ascat3"], main[f"lab_{a}"]) for a in C.ALT_CALLERS}
    s_a = {a: int(main[f"lab_{a}"].notna().sum()) for a in C.ALT_CALLERS}
    feas_drop = all(v < C.FEASIBILITY_MIN_SA for v in s_a.values())
    c1_labels = [] if feas_drop else [a for a in C.ALT_CALLERS if gate.get(a, {}).get("c1_runs_for_label")]
    data = {ep: endpoint_frame(main, ep, C.LANDMARK_DAYS) for ep in C.ENDPOINTS}
    res = {"mode": mode, "plan": "paper/trackC_plan_loop4_2026-12-13.md", "config": asdict(cfg),
           "covariates": covs, "landmark_days": C.LANDMARK_DAYS, "n_main_pre_landmark": int(len(main)),
           "n_all_comers": int(len(allc)), "tss": clus, "S_a": s_a, "feasibility_stop_c1_dropped": feas_drop,
           "gate": gate, "c1_labels_run": c1_labels,
           "software_note": "numpy implementations replace R mice/coxphf/coxphw (R not installed); equality with "
                            "the R packages is not verified"}
    # --- Table 1: agreement + events among flippers -------------------------------------------
    t1 = {}
    for a in C.ALT_CALLERS:
        m = C.agreement_metrics(tables[a])
        ev = {}
        for ep in C.ENDPOINTS:
            d = data[ep]
            dis = (d["lab_ascat3"] != d[f"lab_{a}"]) & d[f"lab_{a}"].notna()
            ev[ep] = {"discordant_in_landmark_set": int(dis.sum()),
                      "events_among_discordant": int((dis & d["event"]).sum())}
        t1[a] = {"kappa": m.get("kappa"), "discordant_n": m.get("discordant"), "n": m.get("n"),
                 "events_among_flippers": ev}
    res["table1"] = t1
    # --- PH check and estimator per endpoint ---------------------------------------------------
    ph = {ep: ph_check(data[ep], covs, c1_labels, cfg, i) for i, ep in enumerate(C.ENDPOINTS)}
    estimator = {ep: ph[ep]["estimator"] for ep in C.ENDPOINTS}
    res["ph"] = ph
    res["estimator"] = estimator
    log(f"[{_time.time() - t0:.0f}s] PH: " + ", ".join(f"{ep}={estimator[ep]}" for ep in C.ENDPOINTS))
    # --- full-data estimates ------------------------------------------------------------------
    full = {ep: full_estimate(data[ep], covs, estimator[ep], c1_labels, cfg, i) for i, ep in enumerate(C.ENDPOINTS)}
    # --- bootstrap ----------------------------------------------------------------------------
    payload = {"cfg": cfg, "data": data, "covs": covs, "estimator": estimator, "c1_labels": c1_labels,
               "unit": unit, "mgmt_missing": bool(main["mgmt"].isna().any())}
    boots = run_bootstrap(payload, cfg)
    log(f"[{_time.time() - t0:.0f}s] bootstrap B={cfg.B} done")
    fails = {ep: sum(bt["ep"][ep]["fail"] is not None for bt in boots) for ep in C.ENDPOINTS}
    nonconv = {ep: int(sum(bt["ep"][ep].get("nonconverged", 0) for bt in boots)) for ep in C.ENDPOINTS}
    res["full_data_nonconverged_fits"] = {ep: full[ep]["nonconverged_fits"] for ep in C.ENDPOINTS}
    res["bootstrap"] = {"B": cfg.B, "unit": unit, "failed_resamples": fails, "nonconverged_fits": nonconv,
                        "no_redraw_rule": "failed resamples are dropped, never redrawn; count reported"}
    # --- C1 -----------------------------------------------------------------------------------
    hyps = [(a, ep) for a in c1_labels for ep in C.ENDPOINTS]
    res["c1"] = c1_inference(full, boots, hyps, C.MARGIN, C.MARGIN_SENS)
    res["c1"]["not_estimable"] = [{"label": a, "decision": "not_estimable"} for a in C.ALT_CALLERS
                                  if a not in c1_labels]
    # --- C2 + tipping point ---------------------------------------------------------------------
    c2 = {}
    for ep in C.ENDPOINTS:
        draws0 = np.array([bt["ep"][ep]["c2_by_delta"].get(0.0, np.nan) if bt["ep"][ep]["fail"] is None else np.nan
                           for bt in boots])
        ci = S.percentile_ci(draws0, C.ALPHA)
        hr_ci = [math.exp(x) for x in ci]
        rub = full[ep]["c2_rubin"]
        rec = {"n": int(len(data[ep])), "events": int(data[ep]["event"].sum()), "estimator": estimator[ep],
               "log_hr": full[ep]["c2_loghr"], "hr": math.exp(full[ep]["c2_loghr"]),
               "bootstrap_ci95_hr": hr_ci, "label": S.c2_label(hr_ci, C.PUBLISHED_HR),
               "rubin_wald_ci95_hr": [math.exp(x) for x in rub.get("ci95", [math.nan, math.nan])],
               "benchmark": "Ma 2020 OS HR 1.57 (single TCGA-free study)"}
        if payload["mgmt_missing"]:
            labels = []
            for delta in cfg.deltas:
                dd = np.array([bt["ep"][ep]["c2_by_delta"].get(float(delta), np.nan) if bt["ep"][ep]["fail"] is None
                               else np.nan for bt in boots])
                labels.append(S.c2_label([math.exp(x) for x in S.percentile_ci(dd, C.ALPHA)], C.PUBLISHED_HR))
            rec["mgmt_tipping"] = {"deltas": list(cfg.deltas), "labels": labels,
                                   **S.tipping_point(list(cfg.deltas), labels)}
        else:
            rec["mgmt_tipping"] = "not applicable: no missing MGMT"
        c2[ep] = rec
    res["c2"] = c2
    # --- selection sensitivity --------------------------------------------------------------------
    sel = {}
    for i, ep in enumerate(C.ENDPOINTS):
        sel[ep] = {}
        for j, (name, lm) in enumerate((("a_all_comers_time0_diagnosis", None), ("b_all_comers_delayed_entry_91d",
                                                                                  C.LANDMARK_DAYS))):
            d = endpoint_frame(allc, ep, lm)
            r = full_estimate(d, covs, estimator[ep], [], cfg, 100 + 10 * i + j)
            diff = r["c2_loghr"] - c2[ep]["log_hr"]
            sel[ep][name] = {"n": int(len(d)), "events": int(d["event"].sum()), "hr": math.exp(r["c2_loghr"]),
                             "rubin_wald_ci95_hr": [math.exp(x) for x in r["c2_rubin"].get("ci95", [math.nan] * 2)],
                             "log_hr_minus_main": diff, "exceeds_0.223": abs(diff) > C.MARGIN}
        sel[ep]["population_dependence_flag"] = any(v["exceeds_0.223"] for v in sel[ep].values())
    res["selection_sensitivity"] = sel
    # --- caller-uncertainty range -----------------------------------------------------------------
    agr = {}
    for i, ep in enumerate(C.ENDPOINTS):
        imps = impute(data[ep], covs, cfg, np.random.default_rng([cfg.seed, 6, i]))
        agr[ep] = {a: caller_uncertainty_range(data[ep], covs, estimator[ep], tables[a], imps, a, cfg, i, j)
                   for j, a in enumerate(C.ALT_CALLERS) if tables[a].n > 0}
    res["caller_uncertainty"] = agr
    res["runtime_s"] = round(_time.time() - t0, 1)
    return res


# =============================================================================================
# Synthetic cohort
# =============================================================================================


def simulate_cohort(seed: int = 1, n_treated: int = 143, n_untreated: int = 90, true_log_hr: float = math.log(1.5),
                    n_sites: int = 30) -> tuple[pd.DataFrame, dict]:
    """TCGA-like synthetic frame (all IDH-wt, diagnosed >= 2005, ASCAT3 present). True deletion status drives
    hazard with HR exp(true_log_hr); ASCAT3/ABSOLUTE/GISTIC are noisy copies of it. Times in days."""
    rng = np.random.default_rng(seed)
    n = n_treated + n_untreated
    w = rng.dirichlet(np.full(n_sites, 0.8))
    site_idx = rng.choice(n_sites, n, p=w)
    sites = [f"{10 + s:02d}" for s in site_idx]
    pid = [f"TCGA-{sites[i]}-{1000 + i:04d}" for i in range(n)]
    treated = np.r_[np.ones(n_treated, bool), np.zeros(n_untreated, bool)]
    true = (rng.random(n) < 0.55).astype(float)

    def noisy(sens, spec, miss):
        lab = np.where(true == 1, rng.random(n) < sens, rng.random(n) > spec).astype(float)
        lab[rng.random(n) < miss] = np.nan
        return lab
    asc = noisy(0.98, 0.98, 0.0)
    absl = noisy(0.90, 0.94, 0.12)
    gis = noisy(0.93, 0.96, 0.04)
    age = rng.normal(59, 11, n)
    mgmt = (rng.random(n) < 0.45).astype(float)
    kps = (rng.random(n) < 0.70).astype(float)
    frail = rng.normal(0, 0.2, n_sites)[site_idx]
    lp = true_log_hr * true + 0.02 * (age - 59) - 0.5 * mgmt - 0.3 * kps + frail + np.where(treated, 0, 0.47)
    pfi_true = rng.exponential(1 / (math.log(2) / 200 * np.exp(lp)))
    os_true = pfi_true + rng.exponential(1 / (math.log(2) / 270 * np.exp(0.5 * lp)))
    cens = rng.uniform(300, 1800, n)
    mgmt_obs = mgmt.copy()
    mgmt_obs[rng.random(n) < 0.25 + 0.1 * (age > 65)] = np.nan
    kps_obs = kps.copy()
    kps_obs[rng.random(n) < 0.25] = np.nan
    df = pd.DataFrame({"pid": pid, "tss": sites, "year": rng.integers(2005, 2013, n), "age": age,
                       "mgmt": mgmt_obs, "kps80": kps_obs, "rt": treated, "tmz": treated, "sequenced": True,
                       "idh_wt": True, "lab_ascat3": asc, "lab_absolute": absl, "lab_gistic": gis,
                       "rna_star": rng.random(n) < 0.75, "true_deletion": true,
                       "PFI_time": np.minimum(pfi_true, cens), "PFI_event": (pfi_true <= cens).astype(int),
                       "OS_time": np.minimum(os_true, cens), "OS_event": (os_true <= cens).astype(int)})
    return df, {"seed": seed, "true_log_hr_on_true_status": true_log_hr, "true_hr": math.exp(true_log_hr),
                "ascat3_sens_spec": [0.98, 0.98], "absolute_sens_spec_missing": [0.90, 0.94, 0.12],
                "gistic_sens_spec_missing": [0.93, 0.96, 0.04], "mgmt_missing": "25% + 10% if age > 65 (MAR)",
                "kps_missing": 0.25, "site_frailty_sd": 0.2, "untreated_log_hazard_shift": 0.47,
                "note": "synthetic; true HR applies to true status, ASCAT3 is a 2% non-differential flip of it"}


def synthetic_gate(df: pd.DataFrame, cfg: Config) -> dict:
    """Runs the pre-lock precision gate on the synthetic cohort (allowed: synthetic data has no seal)."""
    main = df[K.main_cohort_mask(df)]
    counts = {"c0_agreement_main_cohort": {f"ascat3_vs_{a}": C.agreement_metrics(
        C.table_from_labels(main["lab_ascat3"], main[f"lab_{a}"])) for a in C.ALT_CALLERS}}
    eps = {}
    for ep in C.ENDPOINTS:
        d = endpoint_frame(main, ep, C.LANDMARK_DAYS)
        eps[ep] = {"n_at_risk": len(d), "events": int(d["event"].sum())}
    return G.run_gate(counts, {"n_cohort": len(main), "endpoints": eps}, cfg.gate_n_sim, cfg.seed)


# =============================================================================================
# Real data (post-lock only)
# =============================================================================================


def load_real_frame(lock: dict) -> pd.DataFrame:
    """Joins outcomes to the exposure frame. Callable only with the dict returned by check_lock()."""
    if not lock or "REGISTRATION_URL" not in lock:
        raise C.SealedOutcomeError("load_real_frame needs a passed lock check")
    df = K.build_frame()
    cols = ["bcr_patient_barcode"] + [c for pair in C.POSTLOCK_OUTCOME_COLUMNS.values() for c in pair]
    raw = pd.read_csv(C.CLINICAL_CSV, dtype=str, usecols=cols)
    raw["pid"] = raw["bcr_patient_barcode"].str[:12]
    raw = raw.groupby("pid", sort=True).first().reset_index()
    for ep, (ev, tt) in C.POSTLOCK_OUTCOME_COLUMNS.items():
        raw[f"{ep}_event"] = pd.to_numeric(raw[ev], errors="coerce")
        raw[f"{ep}_time"] = pd.to_numeric(raw[tt], errors="coerce")
    return df.merge(raw[["pid"] + [f"{ep}_{k}" for ep in C.ENDPOINTS for k in ("event", "time")]],
                    on="pid", how="left")


def summary_markdown(res: dict) -> str:
    L = [f"# Track C loop 4 {'SYNTHETIC ' if res['mode'] == 'synthetic' else ''}analysis output", "",
         f"Mode: **{res['mode']}**. Plan: `{res['plan']}`. Bootstrap unit: {res['bootstrap']['unit']}, "
         f"B = {res['bootstrap']['B']}, failed resamples {res['bootstrap']['failed_resamples']}.", ""]
    if res["mode"] == "synthetic":
        L += [f"Synthetic truth: {res.get('synthetic_truth')}", ""]
    L += ["## Table 1 (C0 + events among flippers)", "", "| label | n | discordant | kappa | OS ev. flippers | PFI ev. flippers |",
          "|---|---|---|---|---|---|"]
    for a, r in res["table1"].items():
        k = r["kappa"]
        L.append(f"| {a} | {r['n']} | {r['discordant_n']} | {k if k is None else round(k, 3)} | "
                 f"{r['events_among_flippers']['OS']['events_among_discordant']} | "
                 f"{r['events_among_flippers']['PFI']['events_among_discordant']} |")
    L += ["", f"Estimator per endpoint: {res['estimator']}", "", "## C1", ""]
    for h in res["c1"]["hypotheses"]:
        L.append(f"- {h['label']} / {h['endpoint']}: Delta = {h['delta_hat']:.3f}, Holm p = {h['holm_p']:.3f}, "
                 f"Holm-TOST p = {h['holm_tost_p']:.3f}, decision = **{h['decision_margin_0.223']}** "
                 f"(sens. margin: {h['decision_margin_0.105']})")
    for h in res["c1"]["not_estimable"]:
        L.append(f"- {h['label']}: not estimable (gate)")
    L += ["", "## C2", ""]
    for ep, r in res["c2"].items():
        L.append(f"- {ep}: HR {r['hr']:.2f}, bootstrap 95% CI {r['bootstrap_ci95_hr'][0]:.2f}-"
                 f"{r['bootstrap_ci95_hr'][1]:.2f}, label **{r['label']}** (n {r['n']}, events {r['events']}, "
                 f"{r['estimator']}); benchmark single study Ma 2020 OS HR 1.57")
        if isinstance(r["mgmt_tipping"], dict):
            tp = r["mgmt_tipping"]
            L.append(f"  - MGMT tipping: label at 0 = {tp['label_at_0']}, changes at delta "
                     f"{tp['tipping_delta_negative']} / {tp['tipping_delta_positive']}")
        s = res["selection_sensitivity"][ep]
        L.append(f"  - selection sensitivity: (a) HR {s['a_all_comers_time0_diagnosis']['hr']:.2f}, "
                 f"(b) HR {s['b_all_comers_delayed_entry_91d']['hr']:.2f}; population-dependence flag "
                 f"{s['population_dependence_flag']}")
        for a, u in res["caller_uncertainty"][ep].items():
            L.append(f"  - HR range under caller uncertainty ({a}): {u['hr_range_2.5_97.5'][0]:.2f}-"
                     f"{u['hr_range_2.5_97.5'][1]:.2f}")
    L += ["", f"Runtime {res['runtime_s']} s. Software: {res['software_note']}."]
    return "\n".join(L) + "\n"


def write_outputs(res: dict, outdir: Path):
    outdir = Path(outdir)
    if outdir.exists():
        raise C.OverwriteRefusedError(f"refusing to overwrite existing output directory {outdir}")
    outdir.mkdir(parents=True)
    C.write_json_new(outdir / "results.json", C.clean_for_json(res))
    (outdir / "summary.md").write_text(summary_markdown(res), encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--synthetic", action="store_true")
    g.add_argument("--real", action="store_true")
    ap.add_argument("--seed", type=int, default=1, help="synthetic cohort seed (synthetic only)")
    ap.add_argument("--B", type=int, help="bootstrap resamples (synthetic only; real mode is frozen at 2000)")
    ap.add_argument("--m", type=int, help="imputations (synthetic only)")
    ap.add_argument("--agreement-draws", type=int, help="synthetic only")
    ap.add_argument("--gate-n-sim", type=int, help="synthetic only")
    ap.add_argument("--force-c1", action="store_true",
                    help="synthetic only: mark the precision gate as passed so the C1 path is exercised")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--outdir", type=Path)
    a = ap.parse_args(argv)
    cfg = Config.frozen()
    cfg.workers = a.workers
    if a.real:
        if a.force_c1 or any(v is not None for v in (a.B, a.m, a.agreement_draws, a.gate_n_sim, a.outdir)):
            raise SystemExit("real mode uses the frozen configuration; --B/--m/--agreement-draws/--gate-n-sim/"
                             "--outdir are synthetic-only")
        outdir = C.POSTLOCK_OUTDIR
        if outdir.exists():
            raise C.OverwriteRefusedError(f"refusing: {outdir} exists (the analysis runs once)")
        lock = C.check_lock()                         # raises SealedOutcomeError; outcomes untouched so far
        gate_json = json.loads((C.ROOT / lock["PRECISION_GATE_JSON"]).read_text())
        # check_lock already verified gate_json["mode"] == lock GATE_MODE; a planning-mode gate is allowed only
        # when the lock declares it (deviation: item 5 skipped by the user).
        gate = gate_json["labels"]
        df = load_real_frame(lock)
        res = analyse(df, cfg, gate, "real")
        res["lock"] = {k: lock[k] for k in ("REGISTRATION_URL", "REGISTRATION_TIMESTAMP", "PREREG_TYPE",
                                            "GATE_MODE", "ANALYSIS_CODE_SHA256", "EXPOSURE_CHECK")}
    else:
        if a.B is not None:
            cfg.B = a.B
        if a.m is not None:
            cfg.m = a.m
        if a.agreement_draws is not None:
            cfg.agreement_draws = a.agreement_draws
        if a.gate_n_sim is not None:
            cfg.gate_n_sim = a.gate_n_sim
        stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d")
        tag = "_forcedC1" if a.force_c1 else ""
        outdir = a.outdir or C.OUTPUT / f"trackC_synthetic_loop4_{stamp}_seed{a.seed}_B{cfg.B}{tag}"
        if outdir.exists():
            raise C.OverwriteRefusedError(f"refusing to overwrite existing output directory {outdir}")
        df, truth = simulate_cohort(a.seed)
        gate = synthetic_gate(df, cfg)
        if a.force_c1:
            for lab in C.ALT_CALLERS:
                gate[lab]["gate_result_before_forcing"] = gate[lab]["c1_runs_for_label"]
                gate[lab]["c1_runs_for_label"] = True
                gate[lab]["FORCED"] = "synthetic demonstration of the C1 path; never available in real mode"
        res = analyse(df, cfg, gate, "synthetic")
        res["synthetic_truth"] = truth
    write_outputs(res, outdir)
    print(f"wrote {outdir}")
    print(summary_markdown(res))


if __name__ == "__main__":
    main()
