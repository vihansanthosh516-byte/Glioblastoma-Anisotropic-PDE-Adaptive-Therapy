"""Aggregate-only release for Integration. Calibration describes saved scores only."""
import json
from pathlib import Path
import sys
from hashlib import sha256

import numpy as np
from scipy.special import expit, logit
from scipy.optimize import root
from trackA_cdkn2a_workload import OUT, interval, check


def rate(k, n):
    return dict(numerator=k, denominator=n, estimate=k/n, exact95=interval(k,n))


def diagnostic(cache, result):
    # Joint logistic calibration score equations. No individual corrected scores are exported.
    with np.load(cache/"a23-once/probabilities.npz", allow_pickle=False) as a:
        digest = sha256()
        for k in sorted(set(a.files)-{"rna_ix"}):
            digest.update(k.encode())
            digest.update(a[k].astype("<f8").tobytes())
        check(digest.hexdigest()==result["scores_sha256"], "Prediction drift")
        ids, p = a["rna_ix"], a[result["primary"]]
    with np.load(cache/"a23-once/labels.npz", allow_pickle=False) as b:
        y, ix = b["y"], b["ix"]
    check(np.array_equal(ids, np.arange(len(ids))) and len(y)==result["n"]
          and y.sum()==result["events"] and len(np.unique(ix))==len(ix), "Order mismatch")
    p = p[ix]
    r = result["methods"][result["primary"]]
    check(np.all((p>0)&(p<1)) and abs(np.mean((p-y)**2)-r["brier"])<1e-12, "Score mismatch")
    x = np.column_stack([np.ones(len(y)),logit(p)])
    f = lambda a: x.T@(y-expit(x@a))
    sol = root(f, [0.,0.], tol=1e-11)
    check(sol.success and np.max(abs(f(sol.x)))<1e-8, "Calibration undefined")
    q = expit(x@sol.x)
    se = np.sqrt(np.diag(np.linalg.inv(x.T@((q*(1-q))[:,None]*x))))
    return dict(n=len(y), method="Joint logistic calibration of outcome on logit(raw score), Wald 95% intervals",
                intercept=float(sol.x[0]), slope=float(sol.x[1]),
                wald95={k:[float(v-1.959964*s),float(v+1.959964*s)]
                        for k,v,s in zip(("intercept","slope"),sol.x,se)},
                mean_raw=r["mean_probability"], observed=r["observed"], brier=r["brier"],
                limit="Post-test diagnostic only. Small cohort and overprediction. Never transform scores with these coefficients.")


def main(cache):
    names = ["trackA_a23_confirmation/aggregate.json","trackA_a23_readback.json",
             "trackA_a23_workload.json","trackA_a23_release/policy.json","trackA_scorer_fixture.json"]
    result, audit, work, policy, fixture = [json.loads((OUT/n).read_text()) for n in names]
    a = result["primary_operating"]
    check(audit["pass_reproduced"] and result["primary_pass"] and not result["incremental_pass"]
          and not result["full_pass"] and fixture["matches_locked_panel"]
          and policy["primary_cut"]==a["threshold"], "Decision drift")
    tp,fp,tn,fn = [a[k] for k in ["true_positive","false_positive","true_negative","missed"]]
    stats = dict(sensitivity=rate(tp,tp+fn), specificity=rate(tn,tn+fp), ppv=rate(tp,tp+fp), npv=rate(tn,tn+fn))
    for name, field in [("sensitivity","recall"),("specificity","specificity"),("ppv","precision")]:
        check(np.allclose(stats[name]["exact95"],a[field+"_ci95"],atol=1e-10,rtol=0), "Interval drift")
    workload = {}
    for k,n,hits in [("evaluable",a["n"],a["referrals"]),("all_RNA",work["all_usable"],work["priority"]["total"])]:
        workload[k] = dict(DNA_for_all=n, referred=rate(hits,n), first_pass_tests_saved=rate(n-hits,n))
    info = dict(
        status=dict(triage="PASS", incremental="FAIL", full_pass=False, discovery="PDC000204",
                    spent="PDC000446", opening="ae62d1c", result="bd9b847", release=result["release"],
                    restriction="Never rerun or tune. Track A has not used TCGA for this transport check."),
        label="Primary CPTAC GBM, same specimen GDC AscatNGS WGS GRCh38 CDKN2A ENSG00000147889. "
              "Unique valid row with nonnegative integer minimum <= length-weighted median <= maximum. "
              "All zero positive, minimum >=1 negative. Exclude mixed, invalid, duplicate or uncovered calls.",
        scorer=dict(path="src/trackA_cdkn2a_score.py",commit="3eb67a26945eaa4203e712cd82ce86018d9b556a",
                    artifacts="output/trackA_a23_release", method=policy["winner"], threshold=a["threshold"],
                    rule="raw_score >= threshold",input="One uncompressed GDC STAR Counts TSV, # gene-model: GENCODE v36, full gene_id, gene_name, gene_type, unstranded, tpm_unstranded columns",
                    limit="Uncalibrated outside this sample. No clinical use or cross-platform validation."),
        confusion=dict(tp=tp,fp=fp,tn=tn,fn=fn), operating=stats, recall_one_sided_lower95=a["lower95"],
        interval_method="Two-sided 95% Clopper-Pearson. Exact counts supplied for simulation. No prior imposed.",
        operating_limit="Same CPTAC/GDC program. Predictive values depend on prevalence. Mixed calls excluded.",
        workload=workload, mixed=dict(first=work["priority"]["mixed"],later=work["deferred"]["mixed"]),
        workload_limit="First-pass deferrals only. All actually assayed. No measured savings.",
        calibration=diagnostic(cache,result), sources=["output/"+n for n in names],
        integration_limit="Simulation inputs only. AscatNGS and ASCAT3 are distinct workflows. No validation of external-control matching.")
    dest=OUT/"trackA_handoff_2026-12-13.json"
    dest.write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
    check(json.loads(dest.read_text())==info,"Export mismatch")


if __name__=="__main__":
    main(Path(sys.argv[1]))
