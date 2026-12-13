"""A23-R prespecified reporting. All probabilities and thresholds are frozen on entry."""
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import beta,hypergeom
from sklearn.metrics import average_precision_score, roc_auc_score

from trackA_a23_decision import (SEED,COMPARATORS,PROPOSED,contrasts,operating,summarize,test_gate)
from trackA_a23_rna import ROOT,require


def cp(k,n):
    if not n:
        return None
    return [float(beta.ppf(.025,k,n-k+1)) if k else 0.,
            float(beta.ppf(.975,k+1,n-k)) if k<n else 1.]


def describe(r):
    if r is None:
        return None
    return {**r,"recall_ci95":cp(r["true_positive"],r["events"]),
            "specificity_ci95":cp(r["true_negative"],r["n"]-r["events"]),
            "precision_ci95":cp(r["true_positive"],r["referrals"]),
            "workload_ci95":cp(r["referrals"],r["n"])}


def stratified(y,selected,rows):
    versions=[(r["rna"]["workflow_version"],r["dna"]["workflow_version"]) for r in rows]
    pmf=np.ones(1)
    counts=[]
    for ver in sorted(set(versions)):
        mask=np.asarray([v==ver for v in versions])
        n=int(mask.sum())
        events=int(y[mask].sum())
        tests=int(selected[mask].sum())
        hits=int(y[mask & selected].sum())
        pmf=np.convolve(pmf,hypergeom.pmf(np.arange(events+1),n,events,tests))
        counts.append(dict(versions=[v[:9] for v in ver],n=n,events=events,referrals=tests,hits=hits))
    require(abs(pmf.sum()-1)<1e-9,"Stratification error")
    return dict(strata=counts,exact_p=float(min(1,pmf[int(y[selected].sum()):].sum())))


def calibration(y,p):
    b=np.minimum(4,(p*5).astype(int))
    parts=[]
    total=0.
    for j in np.unique(b):
        mask=b==j
        observed=float(y[mask].mean())
        predicted=float(p[mask].mean())
        total+=abs(observed-predicted)*mask.mean()
        parts.append(dict(start=float(j/5),n=int(mask.sum()),predicted=predicted,observed=observed))
    return dict(fixed_width_bins=parts,absolute_gap_weighted=float(total))


def intervals(y,p,indices):
    # Bootstrap multiplicities per row allow exact tie-group ROC and AP in vectorized form.
    unique,inverse=np.unique(-p,return_inverse=True)
    matrix=np.eye(len(unique),dtype=np.int16)[inverse]
    tp=np.cumsum(indices@(matrix*y[:,None]),axis=1)
    fp=np.cumsum(indices@(matrix*(1-y)[:,None]),axis=1)
    mask=(tp[:,-1]>0)&(fp[:,-1]>0)
    tp,fp=tp[mask],fp[mask]
    tpr=tp/tp[:,[-1]]
    fpr=fp/fp[:,[-1]]
    pr=np.divide(tp,tp+fp,out=np.zeros_like(tpr),where=(tp+fp)>0)
    ap=np.sum(pr*np.diff(tpr,axis=1,prepend=0.),axis=1)
    auc=np.sum((tpr+np.column_stack([np.zeros(len(tp)),tpr[:,:-1]]))*
               np.diff(fpr,axis=1,prepend=0.)/2,axis=1)
    return auc,ap


def pct(x):
    return np.percentile(x,[2.5,97.5]).tolist()


def assess(y,scores,groups,files,policy):
    n=len(y)
    require(len(files)==n and len(y)==len(scores["single"]),"Nonpaired data")
    require(set(scores)==set(policy["cuts"]),"Missing benchmark")
    name=policy["winner"]
    cut=policy["primary_cut"]
    require(cut==policy["cuts"][name]["guarded"],"Threshold drift")
    selected=scores[name]>=cut
    rng=np.random.default_rng(SEED)
    draws=rng.integers(n,size=(5000,n))
    indices=np.stack([np.bincount(v,minlength=n) for v in draws]).astype(np.int16)
    methods={}
    briers={k:indices@((p-y)**2)/n for k,p in scores.items()}
    for k,p in scores.items():
        row=summarize(y,p,policy["cuts"][k])
        for t in ("original","guarded"):
            row[t]=describe(row[t])
        row["calibration"]=calibration(y,p)
        roc,ap=intervals(y,p,indices)
        row["bootstrap95"]=dict(brier=pct(briers[k]),roc_auc=pct(roc),pr_auc=pct(ap),
             gain_selected_over_method=pct(briers[k]-briers[name]),
             gain_split_over_method=pct(briers[k]-briers[PROPOSED]))
        row["selected_brier_gain"]=float(np.mean((y-p)**2-(y-scores[name])**2))
        methods[k]=row
    entry=methods[name]["guarded"]
    gains=contrasts(y,scores)
    split=methods[PROPOSED]["original"]
    old_utility=bool(split["recall"]>=.85 and split["lower95"]>=.70 and split["referral_fraction"]<=.8)
    joint=bool(policy["original_superiority_development_pass"] and old_utility and
               all(gains[k]["mean_brier_gain"]>=.02 and gains[k]["sign_p"]<=.05 for k in COMPARATORS))
    subset={}
    for key,v in groups.items():
        size=int(v.sum())
        if not size:
            subset[key]={"n":0}
            continue
        count=int(selected[v].sum())
        subset[key]=dict(n=size,referrals=count,referral_ci95=cp(count,size),
                         observed_zero=int(y[v].sum()),mean_risk=float(scores[name][v].mean()))
    return dict(primary=name,primary_threshold=cut,n=n,events=int(y.sum()),primary_operating=entry,
           primary_pass=test_gate(entry), stratified_sensitivity=stratified(y,selected,files),
           incremental_discovery_pass=policy["original_superiority_development_pass"],
           split_original_utility=old_utility,incremental_pass=joint,full_pass=bool(joint and test_gate(entry)),
           methods=methods,split_vs_other=gains,subgroups=subset,
           uncertainty="Two-sided 95% exact binomial intervals for operating fractions. lower95 is one-sided. Paired percentile bootstrap of frozen predictions with 5000 draws, seed 20261211.",
           limits="One operational WGS call. Same CPTAC/GDC program. Descriptive contrasts do not establish superiority.")


def tests():
    rng=np.random.default_rng(SEED)
    for n in (15,50,75):
        y=rng.integers(0,2,n)
        for p in (rng.random(n),rng.integers(0,6,n)/5,np.full(n,.2)):
            mult=np.stack([np.bincount(rng.integers(n,size=n),minlength=n) for _ in range(8)])
            mult=mult[(mult@y>0)&(mult@y<n)]
            auc,ap=intervals(y,p,mult)
            for i,w in enumerate(mult):
                require(abs(roc_auc_score(y,p,sample_weight=w)-auc[i])<1e-10,"AUC check")
                require(abs(average_precision_score(y,p,sample_weight=w)-ap[i])<1e-10,"AP check")
        rows=[{k:{"workflow_version":"same"} for k in ("rna","dna")}]*n
        s=rng.random(n)
        require(abs(stratified(y,s>=.5,rows)["exact_p"]-operating(y,s,.5)["exact_random_order_p"])<1e-12,"Stratified null")
    return dict(scope="Artificial weighted arrays including constant scores and ties",
                paired_auc_and_ap_checked=True,unstratified_equivalence=True)


if __name__=="__main__":
    result=tests()
    print(result)
    (ROOT/"output/trackA_a23_metrics_fixture.json").write_text(json.dumps(result,indent=2)+"\n")
