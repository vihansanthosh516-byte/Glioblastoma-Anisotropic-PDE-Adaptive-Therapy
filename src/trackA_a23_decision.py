"""The primary A23-R decision rule. No patient-data access, training or flexible thresholds."""
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta, binomtest, hypergeom
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
COMPARATORS = ("prevalence","single","trio","cnvkit","unrestricted","genome","rcane","cnape","copykat")
# Deployment candidates in order of increasing complexity when near-tied.
POLICIES = ("single","trio","constrained","unrestricted","split","cnape","genome")
PROPOSED = "split"
EXTRA = ("constrained","split","no_context","no_flank","nonlocal","locus_only")
SEED = 20261211


def check(y,p):
    if len(y)!=len(p) or set(np.unique(y))!={0,1} or not (np.isfinite(p)&(p>=0)&(p<=1)).all():
        raise ValueError("Invalid outcomes or predictions")


def threshold(y,p,guard=True):
    """Original 90% recall cut or safety-buffered cut, frozen at discovery."""
    check(y,p)
    positives=np.sort(p[y==1])[::-1]
    if not guard:
        return float(positives[(9*len(positives)+9)//10-1])
    # At most 75% referrals on discovery, counting ties. Seek 95% sensitivity.
    # If unattainable use the highest sensitivity inside that budget.
    feasible=[float(t) for t in np.unique(positives)[::-1] if 4*int((p>=t).sum())<=3*len(y)]
    if not feasible:
        return None
    target=(19*len(positives)+19)//20
    return next((t for t in feasible if (positives>=t).sum()>=target),feasible[-1])


def operating(y,p,t):
    if t is None:
        return None
    selected=p>=t
    events=int(y.sum())
    n=len(y)
    referrals=int(selected.sum())
    tp=int(y[selected].sum())
    recall=tp/events
    rate=referrals/n
    low=float(beta.ppf(.05,tp,events-tp+1)) if tp else 0.
    pval=float(hypergeom.sf(tp-1,n,events,referrals))
    return dict(threshold=t,n=n,events=events,referrals=referrals,avoided=n-referrals,
                true_positive=tp,missed=events-tp,false_positive=referrals-tp,
                true_negative=n-events-referrals+tp,recall=recall,lower95=low,referral_fraction=rate,
                precision=tp/referrals if referrals else None,
                specificity=1-(referrals-tp)/(n-events),expected_random_hits=events*rate,
                recall_excess=recall-rate,exact_random_order_p=pval)


def summarize(y,p,cuts):
    check(y,p)
    loss=(y-p)**2
    return dict(brier=float(loss.mean()),roc_auc=float(roc_auc_score(y,p)),
                pr_auc_average_precision=float(average_precision_score(y,p)),
                mean_probability=float(p.mean()),observed=float(y.mean()),calibration_gap=float((p-y).mean()),
                original=operating(y,p,cuts["original"]),guarded=operating(y,p,cuts["guarded"]))


def contrasts(y,pred):
    base=(pred[PROPOSED]-y)**2
    rows={}
    for k,p in pred.items():
        if k==PROPOSED:
            continue
        losses=(y-p)**2
        gain=losses-base
        wins=int((gain>.02).sum())
        rows[k]=dict(mean_brier_gain=float(gain.mean()),margin_wins=wins,
                     oracle_win_ceiling=int((losses>.02).sum()),
                     sign_p=float(binomtest(wins,len(y),.5,alternative="greater").pvalue))
    return rows


def choose(y,pred):
    if len(y)<60 or min(np.bincount(y,minlength=2))<15:
        raise ValueError("Discovery floor not met")
    if set(pred)!=set(COMPARATORS+EXTRA):
        raise ValueError("Incomplete development benchmark")
    cuts={k:dict(original=threshold(y,p,False),guarded=threshold(y,p,True)) for k,p in pred.items()}
    rows={k:summarize(y,p,cuts[k]) for k,p in pred.items()}
    eligible=[]
    for k in POLICIES:
        r=rows[k]["guarded"]
        if (r is not None and r["recall"]>=.90 and r["referral_fraction"]<=.75 and
                r["recall_excess"]>=.15-1e-12 and rows["prevalence"]["brier"]-rows[k]["brier"]>=.02):
            eligible.append(k)
    winner=None
    if eligible:
        best=min(rows[k]["brier"] for k in eligible)
        winner=next(k for k in eligible if rows[k]["brier"]<=best+.01)
    gains=contrasts(y,pred)
    strict=all(rows[k]["brier"]>.02 and gains[k]["mean_brier_gain"]>=.02 and
               2*gains[k]["margin_wins"]>len(y) for k in COMPARATORS)
    return dict(eligible=eligible,winner=winner,cuts=cuts,methods=rows,gains=gains,
                original_superiority_development_pass=strict)


def test_gate(r):
    return (r is not None and r["n"]>=50 and min(r["events"],r["n"]-r["events"])>=15
            and r["recall"]>=.85 and r["lower95"]>=.70 and r["referral_fraction"]<=.80
            and r["recall_excess"]>=.15-1e-12 and r["exact_random_order_p"]<=.05)


def selftest():
    y=np.r_[np.ones(40,dtype=int),np.zeros(40,dtype=int)]
    p=np.where(y==1,.93,.07)
    pred={k:p.copy() for k in COMPARATORS+EXTRA}
    pred["prevalence"]=np.full(80,.5)
    result=choose(y,pred)
    assert result["winner"]=="single" and not result["original_superiority_development_pass"]
    assert test_gate(result["methods"]["single"]["guarded"])
    assert threshold(y,pred["prevalence"]) is None
    assert threshold(y,pred["prevalence"],False)==.5
    assert not test_gate(operating(y,p,.01))
    mixed=np.linspace(.99,.01,len(y))
    assert threshold(y,mixed,False)==mixed[35] and threshold(y,mixed)==mixed[37]
    tie=np.r_[np.repeat(.8,37),np.repeat(.2,43)]
    assert threshold(y,tie)==.8
    assert choose(y,{k:np.full(80,.5) for k in pred})["winner"] is None
    rng=np.random.default_rng(SEED)
    for _ in range(200):
        a=rng.integers(0,2,80)
        b=rng.integers(0,15,80)/14
        candidates=[v for v in np.unique(b) if (b>=v).mean()<=.75 and (b[a==1]>=v).any()]
        gold=max(candidates,key=lambda v:(min(.95,(b[a==1]>=v).mean()),v),default=None)
        assert threshold(a,b)==gold
    return dict(scope="Artificial fixtures only",checks=["perfect prediction with tied models",
        "all referred fails","threshold ties","no signal stops","exhaustive comparison on 200 tied-score arrays"],
        utility_possible=True,superiority_required_for_utility=False,seed=SEED)


if __name__=="__main__":
    out=selftest()
    print(out)
    (ROOT/"output/trackA_a23_decision_fixture.json").write_text(json.dumps(out,indent=2)+"\n")
