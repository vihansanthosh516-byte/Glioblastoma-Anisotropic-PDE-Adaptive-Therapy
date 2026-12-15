"""Synthetic finite-state checks for a mathematical design hypothesis. No study data, model or scorer."""
from pathlib import Path
import json
from itertools import combinations, combinations_with_replacement, product
import numpy as np
from scipy.special import expit

OUTPUT=Path(__file__).resolve().parents[1]/'output'/'trackA_profile_identities.json'


def intercept_profile(x,b):
    """Compute F_t for t=0,...,n for many panels, with explicit endpoint limits."""
    n=x.shape[1]
    t=np.arange(1,n,dtype=float)[None,:]
    lo=np.full((len(x),n-1),-50.0)
    hi=-lo
    offset=b*x[:,None,:]
    assert (expit(lo[:,:,None]+offset).sum(2)<t).all()
    assert (expit(hi[:,:,None]+offset).sum(2)>t).all()
    for _ in range(62):
        mid=(hi+lo)*0.5
        move=expit(mid[:,:,None]+offset).sum(2)<t
        lo=np.where(move,mid,lo)
        hi=np.where(move,hi,mid)
    p=expit((0.5*(hi+lo))[:,:,None]+offset)
    err=np.max(np.abs(p.sum(2)-t))
    assert err<1e-11
    f=np.column_stack([np.zeros(len(x)),(p*x[:,None,:]).sum(2),x.sum(1)])
    assert np.diff(f,n=2,axis=1).max()<1e-10
    return f,float(err)


def direct_width(x,f,observed):
    """Brute-force verification: group all possible outcomes by observed bits."""
    n=x.shape[1]
    labels=np.array(list(product([0,1],repeat=n)),dtype=int)
    scores=x@labels.T-f[:,labels.sum(1)]
    codes=labels[:,observed]@(2**np.arange(len(observed)))
    blocks=scores[:,np.argsort(codes)].reshape(len(x),2**len(observed),-1)
    return np.ptp(blocks,axis=2).max(1)


def reduced_width(x,f,missing):
    """Prefix-max identity for positive b. x is sorted and columns are fixed."""
    m=len(missing)
    n=x.shape[1]
    z=x[:,sorted(missing)]
    low=np.column_stack([np.zeros(len(x)),np.cumsum(z,axis=1)])
    high=np.column_stack([np.zeros(len(x)),np.cumsum(z[:,::-1],axis=1)])
    j=np.arange(m+1)
    prefix=np.maximum.accumulate(high-f[:,j],axis=1)
    lower=prefix[:,np.minimum(j,m-j)]+f[:,j]-low
    if m==0:return lower[:,0]
    prefix=np.maximum.accumulate(-low-f[:,n-j],axis=1)
    q=j[1:]
    upper=high[:,q]+f[:,n-q]+prefix[:,np.minimum(q-1,m-q)]
    return np.maximum(lower.max(1),upper.max(1))


def one_grid(values,n,k,slopes,failure_caps):
    x=np.array(list(combinations_with_replacement(values,n)),dtype=float)
    assert (np.diff(x,axis=1)>=0).all()
    x=x[np.ptp(x,axis=1)>0]
    panels=len(x)
    all_ids=set(range(n))
    batches=list(combinations(range(n),k))
    eff=np.column_stack([expit(x[:,a]).sum(1) for a in batches])
    assert np.allclose(eff.max(1),eff[:,-1])
    two_tail=np.array([any(tuple(range(l))+tuple(range(n-k+l,n))==a for l in range(k+1)) for a in batches])
    cap=eff.max(1)*0.90
    feasible=eff>=cap[:,None]-1e-12
    result=dict(n=n,k=k,slopes=slopes,score_grid=values,panels=panels,
                batches_per_panel=len(batches),max_intercept_equation_error=0,
                max_width_identity_error=0,max_failure_reduction_error=0,
                observed_sets_checked=0,robust_batch_widths_checked=0,comparisons=[])
    profiles=[]
    for b in slopes:
        f,err=intercept_profile(x,b)
        result['max_intercept_equation_error']=max(err,result['max_intercept_equation_error'])
        by_observed={}
        for h in failure_caps:
            for obs in combinations(range(n),k-h):
                brute=direct_width(x,f,obs)
                fast=reduced_width(x,f,all_ids-set(obs))
                diff=np.max(np.abs(brute-fast))
                assert diff<1e-9
                result['max_width_identity_error']=max(float(diff),result['max_width_identity_error'])
                result['observed_sets_checked']+=panels
                by_observed[obs]=brute
        profiles.append(by_observed)
    for h in failure_caps:
        widths=[]
        for batch in batches:
            all_possibilities=np.maximum.reduce([table[obs] for table in profiles
                                                for obs in combinations(batch,k-h)])
            # Removing h labels from the tails suffices. Leave k-h consecutive labels observed.
            tail_possibilities=np.maximum.reduce([table[batch[i:i+k-h]] for table in profiles
                                                  for i in range(h+1)])
            gap=float(np.max(np.abs(all_possibilities-tail_possibilities)))
            assert gap<1e-9
            result['max_failure_reduction_error']=max(gap,result['max_failure_reduction_error'])
            result['robust_batch_widths_checked']+=panels
            widths.append(all_possibilities)
        w=np.column_stack(widths)
        best=np.where(feasible,w,np.inf).min(1)
        tails=np.where(feasible&two_tail[None,:],w,np.inf).min(1)
        gap=tails-best
        assert gap.min()>-1e-10
        row=dict(failures=h,nominal_yield_fraction_floor=0.90,strict_tolerance=1.e-8,
                 panels_improving_on_highest_k=int((w[:,-1]-best>1e-8).sum()),
                 panels_improving_on_best_eligible_two_tail=int((gap>1e-8).sum()),
                 max_absolute_advantage_over_two_tail=float(gap.max()))
        if gap.max()>1e-8:
            s=int(gap.argmax())
            t=int(np.where(feasible[s]&two_tail,w[s],np.inf).argmin())
            r=int(np.where(feasible[s],w[s],np.inf).argmin())
            row['example_at_max_gap']=dict(logits=x[s].tolist(),minimum_nominal=float(cap[s]),
                optimum_indices=batches[r],optimum_sum_p=float(eff[s,r]),optimum_width=float(w[s,r]),
                two_tail_indices=batches[t],two_tail_sum_p=float(eff[s,t]),two_tail_width=float(w[s,t]))
        result['comparisons'].append(row)
    return result


def main():
    if not __debug__:raise RuntimeError("Assertions are required")
    data=dict(purpose="Synthetic design falsification only. No cohort, no fitted predictor, no assay result.",
        quantity="Maximum difference in the calibration profile score at the listed fixed slopes over binary completions agreeing on observed entries and all allowed failures. Supremum includes constant label vectors by limits. This is neither a slope interval nor a calibration guarantee.",
        convention="All nonconstant sorted multisets of grid logits, 0-based positions. Two tails means a union of a prefix and suffix in score order. The complete enumeration is a mathematical check, not a deployable solver. The 90% nominal sum constraint is illustrative, not an archive budget. Ties or scale differences can affect the example.",
        grid=one_grid([-4,-2.5,-1.5,-0.5,0,0.5,1.5,2.5,4],6,3,[0.8,1.2],[0,1,2]))
    OUTPUT.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n","utf8")
    print(json.loads(OUTPUT.read_text('utf8'))['grid'])


if __name__=="__main__":main()
