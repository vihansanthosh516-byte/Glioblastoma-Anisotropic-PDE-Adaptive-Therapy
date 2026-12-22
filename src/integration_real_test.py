"""One-time real-data test, TCGA-LGG (paper/integration_real_test_rules_2026-12-21.md, notes (e) and later).

Modes
  rehearse dev|gate  SIMULATED survival on the real label records: runs the exact scoring code below and counts how often it passes
  fetch              downloads LGG survival and covariates. Refuses without the user's OK line in the rules file
  real               the one-time test. Refuses if it was already run
Primary method: impact_seq_100 = the published choice idea of Tao, Zeng and Lin 2020, per patient and in rounds, with the
raw-signal two-phase likelihood. It is NOT a new method. Second method (no pass/fail): info_100, ours.
"""
import csv
import json
import sys
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace

import integration_pavl_gate as G  # sets single-thread BLAS before numpy loads
import numpy as np

import integration_gap_try as T
import integration_pavl as M
import integration_qba_harness as H
import integration_qba_learn as L
import integration_qba_rivals as R
import integration_real_test_power as P
import integration_wgs_cdkn2a as W
from integration_qba_correct import _Problem

STUDY = "lgg_tcga_pan_can_atlas_2018"
DIR = W.ROOT / "data" / "external" / "cbioportal_lgg"
CLIN = DIR / "clinical_os.json"
RULES = W.ROOT / "paper" / "integration_real_test_rules_2026-12-21.md"
OK_LINE = "USER OK TO OPEN LGG SURVIVAL:"
PRIMARY, SECOND, B = "impact_seq_100", "info_100", 100
CHOICE = ("random", "unsure", "tao", "impact_seq", "info")
RIVALS = ("naive", "logF22", "rc", "mcsimex", "random_100", "rake", "valonly")  # methods that do not choose patients
NULL = "random_b_100"  # a second random choice; only in the rehearsal, to count false passes
N_PILOT, N_BOOT, PER_BOOT, SEED_PILOT, SEED_BOOT = 200, 500, 4, 7_600_000_000, 7_700_000_000
REH = {"dev": (8, 8_510_000_000), "gate": (24, 8_600_000_000)}
REH_FULL, REH_PILOT, REH_BOOT, REH_WORKERS, BETAS = 6, 30, 20, 5, (0.5, 1.0, 1.5)


def labels():
    """One row per patient: sample, WGS loss (c < 0.5), WGS loss (raw log2 < -1), GISTIC -2, array signal."""
    S = {r["sampleId"]: float(r["value"]) for r in json.loads((DIR / "log2cna_raw.json").read_text())}
    g = {r["sampleId"]: r["value"] for r in json.loads((DIR / "gistic_cdkn2a.json").read_text())}
    pur, out, seen = {}, [], set()
    with W.PUR.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                pur[r["sample"][:16]] = (float(r["purity"]), float(r["ploidy"]))
            except ValueError:
                pass
    for m in sorted(json.loads((W.SEG / "manifest.json").read_text())["files"], key=lambda x: x["sample"]):
        s = m["sample"]
        if m["project"] != "TCGA-LGG" or m["pid"] in seen:
            continue
        seen.add(m["pid"])
        if s not in pur or s[:15] not in S or s[:15] not in g:
            continue
        lg, (p, q) = W.signal(W.SEG / "seg" / f"{m['id']}.seg.txt")[0], pur[s]
        if lg is None:
            continue
        c = (2 ** lg * (p * q + 2 * (1 - p)) - 2 * (1 - p)) / p
        out.append((s[:15], float(c < 0.5), float(lg < -1.0), float(g[s[:15]] == -2), S[s[:15]]))
    return out


def make(t, e, x, w, S, z):
    return SimpleNamespace(time=t, event=e, x_true=x, x_obs=w, S=S, z=z, mgmt=z[:, 1], false_event=np.zeros(len(t), bool))


def take(d, i):
    return make(d.time[i], d.event[i], d.x_true[i], d.x_obs[i], d.S[i], d.z[i])


def label_only(d, se, sp):
    """logF22 and regression calibration, exactly as in integration_qba_learn.one, without its unused profile curve."""
    prob = _Problem(d.time, d.event, d.x_obs, d.z, d.mgmt, H.bias_for(se, sp, 0.0), 6)
    st = prob.start()
    return float(L.fit_penalised(prob, st, "logF", 2.0)[0][0]), float(L.fit_rc(prob, st)[0])


def estimates(d, rng, lite=False, null=False):
    """Every method on one data set with one random order of patients (same random checks for all methods).
    lite: only the cheap ones (rehearsal bootstraps)."""
    order, e = rng.permutation(len(d.time)), {"naive": M.cox1(d, d.x_obs)}

    def add(names, f):
        try:
            v = f()
        except Exception:  # a failed fit stays NaN; the score rule gives it a bad distance and it is counted
            v = [np.nan] * len(names)
        e.update(zip(names, map(float, v)))
    for r in ("random", "impact_seq") if lite else CHOICE:
        add([f"{r}_{B}"], lambda: [T.fit(d, T.choose(rng, d, r, B, order))[1][0]])
    if null:
        add([NULL], lambda: [T.fit(d, T.choose(rng, d, "random", B, rng.permutation(len(order))))[1][0]])
    val = np.zeros(len(order), bool)
    val[order[:B]] = True
    se, sp = P.se_sp(d, val)
    add(["logF22", "rc"], lambda: label_only(d, se, sp))
    if lite:
        return e
    add(["mcsimex"], lambda: [R.mcsimex(d, se, sp, rng)[0]])

    def two():
        rk = R.rake(d, P.FixedVal(val))
        return rk[0], rk[2]
    add(["rake", "valonly"], two)
    return e


def distances(rows, refs):
    """rows: list of estimate dicts; refs: reference log HR per row. Returns names, distances (runs x methods), failures."""
    names = list(rows[0])
    D = np.abs(np.clip(np.array([[r[k] for k in names] for r in rows]), -5, 5) - np.asarray(refs)[:, None])
    bad = np.isnan(D)
    D = np.where(bad, np.maximum(D[:, :1], np.nanmax(np.where(bad, -1, D), 0)), D)
    return names, D, dict(zip(names, bad.sum(0).tolist()))


def pilot_job(a):
    d, seed = a
    return estimates(d, np.random.default_rng(seed))


def boot_job(a, lite=False):
    """One patient bootstrap: the mean distance over PER_BOOT random orders (the same quantity as rule 1)."""
    d, seed = a
    rng = np.random.default_rng(seed)
    b = take(d, rng.integers(0, len(d.time), len(d.time)))
    n, D, bad = distances([estimates(b, rng, lite, lite) for _ in range(PER_BOOT)], [M.cox1(b, b.x_true)] * PER_BOOT)
    return dict(zip(n, D.mean(0).tolist())), sum(bad.values())


def score(pil, boo, ref, cand=PRIMARY, more=None):
    """Rules 1 and 2."""
    n, D, bad = distances(pil, [ref] * len(pil))
    mean = dict(zip(n, D.mean(0).tolist()))
    if more:  # rehearsal: extra random orders for the cheap methods
        n2, D2, bad2 = distances([{k: p[k] for k in more[0]} for p in pil] + more, [ref] * (len(pil) + len(more)))
        mean, bad = {**mean, **dict(zip(n2, D2.mean(0).tolist()))}, {**bad, **bad2}
    rival = min((k for k in RIVALS if k in mean), key=mean.get)
    share = {k: float(np.mean([b[cand] < b[k] for b, _ in boo])) for k in boo[0][0] if k != cand}
    vs = [rival] if rival in share else ["naive", "random_100", "logF22", "rc"]  # rehearsal: some rivals have no bootstrap, so all must hold
    return {"mean_distance": mean, "best_rival": rival, "boot_share_closer_than": share, "failed_pilot": bad, "failed_boot": sum(f for _, f in boo),
            "boot_mean_distance": {k: float(np.mean([b[k] for b, _ in boo])) for k in boo[0][0]},
            "rule1": bool(mean[cand] < mean[rival]), "rule2": bool(min(share[k] for k in vs) >= 0.90)}


# ---------------------------------------------------------------- rehearsal (SIMULATED survival)

def world(rng, lab, beta):
    """Real label records drawn with replacement. Loss goes with IDH-wildtype, grade 3 and age (ASSUMED strengths)."""
    x, xr, w, S = np.array([r[1:] for r in lab])[rng.integers(0, len(lab), len(lab))].T
    n = len(x)
    z = np.column_stack([rng.standard_normal(n) + 0.5 * x, rng.random(n) < np.where(x == 1, 0.8, 0.45), rng.random(n) < np.where(x == 1, 0.5, 0.15)]).astype(float)
    t = rng.exponential(1 / (0.02 * np.exp(beta * x + z @ np.array([0.5, 0.5, 1.2]))))
    f, k = rng.exponential(1.0, n), np.linspace(-6, 9, 90)
    c = f * np.exp(np.interp(0.245, [np.mean(t <= f * np.exp(a)) for a in k], k))
    d = make(np.minimum(t, c), t <= c, x, w, S, z)
    return d, make(d.time, d.event, xr, w, S, z)


def world_job(a):
    lab, beta, seed = a
    rng = np.random.default_rng(seed)
    d, dr = world(rng, lab, beta)
    ref, refr = M.cox1(d, d.x_true), M.cox1(dr, dr.x_true)
    sd = rng.integers(0, 2 ** 62, 2 * REH_PILOT + REH_BOOT)
    pil = [estimates(d, np.random.default_rng(s), null=True) for s in sd[:REH_FULL]]
    more = [estimates(d, np.random.default_rng(s), True, True) for s in sd[REH_FULL:REH_PILOT]]
    raw = [estimates(dr, np.random.default_rng(s), True, True) for s in sd[REH_PILOT:2 * REH_PILOT]]
    boo = [boot_job((d, s), True) for s in sd[2 * REH_PILOT:]]
    out = {}
    for cand in (PRIMARY, NULL):
        s, r = score(pil, boo, ref, cand, more), score(raw, boo, refr, cand)
        out[cand] = {**s, "rule3": r["rule1"]}
    return out


def rehearse(mode):
    n, seed = REH[mode]
    out = L.OUTPUT / f"integration_real_test_rehearsal_{mode}_2026-12-21.json"
    if mode == "gate" and out.exists():
        raise SystemExit("the rehearsal gate was already run")
    lab, t0 = labels(), time.time()
    jobs = [(lab, b, seed + 1000 * i + j) for i, b in enumerate(BETAS) for j in range(n)]
    with ProcessPoolExecutor(REH_WORKERS) as ex:
        res = list(ex.map(world_job, jobs))
    cells = []
    for i, b in enumerate(BETAS):
        rs = res[i * n:(i + 1) * n]
        s = [r[PRIMARY] for r in rs]
        m = lambda key, k: float(np.mean([x[key][k] for x in s]))
        names = list(s[0]["mean_distance"])
        cells.append({"beta": b, "mean_distance": {k: round(m("mean_distance", k), 4) for k in names},
                      "primary_closer_than": {k: round(float(np.mean([x["mean_distance"][PRIMARY] < x["mean_distance"][k] for x in s])), 3) for k in names if k != PRIMARY},
                      "boot_share_closer_than": {k: round(m("boot_share_closer_than", k), 3) for k in s[0]["boot_share_closer_than"]},
                      **{f"pass_rate_{c}": {**{q: round(float(np.mean([r[c][q] for r in rs])), 3) for q in ("rule1", "rule2", "rule3")},
                                            "all_3": round(float(np.mean([r[c]["rule1"] and r[c]["rule2"] and r[c]["rule3"] for r in rs])), 3)}
                         for c in (PRIMARY, NULL)},
                      "failed_fits": int(sum(sum(x["failed_pilot"].values()) + x["failed_boot"] for x in s))})
    avg = {k: round(float(np.mean([c["mean_distance"][k] for c in cells])), 4) for k in cells[0]["mean_distance"]}
    gate = {"1_lowest_vs_rivals": avg[PRIMARY] < min(avg[k] for k in RIVALS),
            "2_never_5pct_worse_than_naive": all(c["mean_distance"][PRIMARY] <= 1.05 * c["mean_distance"]["naive"] for c in cells),
            "3_closer_than_naive_75pct_at_beta1": cells[1]["primary_closer_than"]["naive"] >= 0.75}
    power, false = (round(float(np.mean([c[f"pass_rate_{k}"]["all_3"] for c in cells])), 3) for k in (PRIMARY, NULL))
    gate |= {"4_pass_rate_at_least_50pct": power >= 0.5, "5_false_pass_rate_at_most_10pct": false <= 0.1}
    out.write_text(json.dumps({"simulated_survival": True, "mode": mode, "worlds_per_cell": n, "pilots": REH_PILOT, "pilots_costly_methods": REH_FULL, "boots": REH_BOOT, "seed": seed,
                               "n_patients": len(lab), "average": avg, "pass_rate": power, "false_pass_rate": false, "gate": gate, "GATE_PASS": all(gate.values()), "cells": cells}, indent=1))
    print("seconds", round(time.time() - t0), "patients", len(lab), "losses", sum(r[1] for r in lab), sum(r[2] for r in lab), "pass", power, "false pass", false, gate)
    print({k: avg[k] for k in sorted(avg, key=avg.get)})
    for c in cells:
        print(json.dumps({k: v for k, v in c.items() if k != "mean_distance"}))


# ---------------------------------------------------------------- real data

def get(kind, attrs):
    req = urllib.request.Request(f"https://www.cbioportal.org/api/studies/{STUDY}/clinical-data?clinicalDataType={kind}&attributeId={attrs}&pageSize=100000",
                                 headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def fetch():
    if not any(x.startswith(OK_LINE) for x in RULES.read_text(encoding="utf-8").splitlines()):
        raise SystemExit("no user OK in the rules file: LGG survival stays closed")
    if CLIN.exists():
        raise SystemExit("already downloaded")
    out = {a: {r["patientId" if k == "PATIENT" else "sampleId"]: r["value"] for r in get(k, a)}
           for k, a in (("PATIENT", "OS_MONTHS"), ("PATIENT", "OS_STATUS"), ("PATIENT", "AGE"), ("PATIENT", "SUBTYPE"), ("SAMPLE", "GRADE"))}
    CLIN.write_text(json.dumps(out, indent=0))
    print({k: len(v) for k, v in out.items()})


def join(lab, c):
    """Complete cases only. An unknown code stops the run."""
    ev = {"1:DECEASED": 1, "0:LIVING": 0, "DECEASED": 1, "LIVING": 0}
    gr = {"G2": 0, "G3": 1}
    idh = {"LGG_IDHwt": 1, "LGG_IDHmut-codel": 0, "LGG_IDHmut-non-codel": 0}
    rows, drop = [], {}
    for s, x, xr, w, S in lab:
        p, v = s[:12], {}
        raw = {"time": c["OS_MONTHS"].get(p), "event": c["OS_STATUS"].get(p), "age": c["AGE"].get(p), "grade": c["GRADE"].get(s), "idh": c["SUBTYPE"].get(p)}
        miss = [k for k, a in raw.items() if a is None or str(a).strip() in ("", "NA", "[Not Available]")]
        if not miss:
            v = {"time": float(raw["time"]), "event": ev[raw["event"]], "age": float(raw["age"]), "grade": gr[raw["grade"]], "idh": idh[raw["idh"]]}
            if v["time"] <= 0:
                miss = ["time_not_above_0"]
        if miss:
            drop[miss[0]] = drop.get(miss[0], 0) + 1
            continue
        rows.append((v["time"], v["event"], x, xr, w, S, v["age"], v["grade"], v["idh"]))
    a = np.array(rows, float)
    age = (a[:, 6] - a[:, 6].mean()) / a[:, 6].std()
    z = np.column_stack([age, a[:, 7], a[:, 8]])
    return (make(a[:, 0], a[:, 1] == 1, a[:, 2], a[:, 4], a[:, 5], z), make(a[:, 0], a[:, 1] == 1, a[:, 3], a[:, 4], a[:, 5], z), drop)


def run_real(d, dr, drop, n_pilot=N_PILOT, n_boot=N_BOOT):
    ref, refr = M.cox1(d, d.x_true), M.cox1(dr, dr.x_true)
    with ProcessPoolExecutor(G.WORKERS) as ex:
        pil = list(ex.map(pilot_job, [(d, SEED_PILOT + i) for i in range(n_pilot)], chunksize=5))
        raw = list(ex.map(pilot_job, [(dr, SEED_PILOT + i) for i in range(n_pilot)], chunksize=5))
        boo = list(ex.map(boot_job, [(d, SEED_BOOT + i) for i in range(n_boot)], chunksize=5))
    s, r = score(pil, boo, ref), score(raw, boo, refr)
    s["rule3"] = r["rule1"]
    losses, deaths = int(d.x_true.sum()), int(d.event.sum())
    enough = losses >= 25 and deaths >= 60
    return {"n": len(d.time), "losses": losses, "losses_raw_rule": int(dr.x_true.sum()), "calls": int(d.x_obs.sum()), "deaths": deaths, "dropped": drop,
            "deaths_with_loss": int((d.event & (d.x_true == 1)).sum()), "reference_logHR": ref, "reference_logHR_raw_rule": refr, "naive_logHR": pil[0]["naive"],
            "enough_data": enough, **s, "raw_rule": {k: r[k] for k in ("mean_distance", "best_rival", "rule1")},
            "mean_estimate": {k: float(np.nanmean([p[k] for p in pil])) for k in pil[0]},
            "PASS": bool(enough and s["rule1"] and s["rule2"] and s["rule3"])}


def real():
    out = L.OUTPUT / "integration_real_test_2026-12-21.json"
    if out.exists():
        raise SystemExit("the one-time test was already run")
    res = run_real(*join(labels(), json.loads(CLIN.read_text())))
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


def selftest():
    """Join and full real path on FAKE clinical values (small counts). Also checks that the closed door stays closed."""
    lab, rng = labels(), np.random.default_rng(8_490_000_000)
    d, _ = world(rng, lab, 1.0)
    c = {k: {} for k in ("OS_MONTHS", "OS_STATUS", "AGE", "SUBTYPE", "GRADE")}
    for i, r in enumerate(lab):
        p = r[0][:12]
        c["OS_MONTHS"][p], c["OS_STATUS"][p] = str(d.time[i]), ["0:LIVING", "1:DECEASED"][int(d.event[i])]
        c["AGE"][p], c["GRADE"][r[0]] = str(45 + 13 * d.z[i, 0]), ["G2", "G3"][int(d.z[i, 1])]
        c["SUBTYPE"][p] = ["LGG_IDHmut-codel", "LGG_IDHwt"][int(d.z[i, 2])]
    del c["AGE"][lab[0][0][:12]]
    c["OS_MONTHS"][lab[1][0][:12]] = "0"
    a, ar, drop = join(lab, c)
    assert drop == {"age": 1, "time_not_above_0": 1} and len(a.time) == len(lab) - 2
    assert np.array_equal(a.x_true, [r[1] for r in lab[2:]]) and np.array_equal(ar.x_true, [r[2] for r in lab[2:]])
    assert np.allclose(a.time, d.time[2:]) and np.array_equal(a.event, d.event[2:]) and abs(a.z[:, 0].std() - 1) < 1e-9
    c["GRADE"][lab[5][0]] = "G9"
    try:
        join(lab, c)
        raise AssertionError("unknown grade was accepted")
    except KeyError:
        pass
    r = run_real(a, ar, drop, 6, 6)
    assert set(r["mean_distance"]) >= {"naive", PRIMARY, SECOND, "mcsimex", "rake", "valonly", "rc", "logF22"}
    print("selftest ok", {k: r[k] for k in ("n", "losses", "losses_raw_rule", "deaths", "best_rival", "failed_pilot")})


if __name__ == "__main__":
    {"rehearse": lambda: rehearse(sys.argv[2]), "fetch": fetch, "real": real, "selftest": selftest}[sys.argv[1]]()
