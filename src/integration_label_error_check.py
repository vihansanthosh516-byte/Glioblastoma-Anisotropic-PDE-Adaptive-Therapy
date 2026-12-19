"""Real label-error structure for CDKN2A deletion calls (labels + covariates only; no outcome columns used)."""
import json, sys
from itertools import combinations
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import trackC_cdkn2a_analysis as A, trackC_cdkn2a_cohort as K, trackC_cdkn2a_common as C
OUT = Path(__file__).resolve().parent.parent / "output" / "integration_label_error_check_2026-12-19.json"
df = A.load_real_frame(C.check_lock())
labs = [c for c in df.columns if c.startswith("lab_")]
res = {"label_columns": labs, "cohorts": {}}
for name, m in {"main": K.main_cohort_mask(df), "all": np.ones(len(df), bool), "non_main": ~K.main_cohort_mask(df)}.items():
    d = df[m]
    r = {"n": int(len(d)), "n_nonmissing": {c: int(d[c].notna().sum()) for c in labs},
         "prevalence": {c: round(float(d[c].mean()), 3) for c in labs}, "pairs": {}}
    for a, b in combinations(labs, 2):
        x = d[[a, b] + [c for c in ("age", "mgmt", "kps80") if c in d]].dropna(subset=[a, b])
        if len(x) < 10: continue
        dis = x[a] != x[b]
        p = {"n": int(len(x)), "agree": round(float(1 - dis.mean()), 3),
             f"P({b}=1|{a}=1)": round(float(x.loc[x[a] == 1, b].mean()), 3),
             f"P({b}=0|{a}=0)": round(float(1 - x.loc[x[a] == 0, b].mean()), 3)}
        for cv in ("age", "mgmt", "kps80"):
            if cv in x and x[cv].notna().sum() > 10:
                p[f"{cv}_mean_disagree_vs_agree"] = [round(float(x.loc[dis, cv].mean()), 3), round(float(x.loc[~dis, cv].mean()), 3)]
        r["pairs"][f"{a}~{b}"] = p
    full = d[labs].dropna()
    r["all_callers_complete_n"] = int(len(full))
    if len(full):
        k = full.sum(axis=1)
        r["n_callers_positive_hist"] = {int(i): int((k == i).sum()) for i in range(len(labs) + 1)}
    res["cohorts"][name] = r
OUT.write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
