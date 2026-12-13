"""Synthetic design stress tests and exact conditional policy power. No patient data."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import binom, beta, hypergeom

ROOT = Path(__file__).resolve().parents[1]
SEED = 20261211
MARGIN = 0.02


def sign_wins(n):
    return int(binom.isf(.05,n,.5))+1


def exact_policy(n, events, sensitivity, specificity):
    # All models and thresholds assumed fixed before the independent test.
    t = np.arange(events+1)[:, None]
    f = np.arange(n-events+1)[None,:]
    mass = binom.pmf(t,events,sensitivity)*binom.pmf(f,n-events,1-specificity)
    recall_floor = beta.ppf(.05,t,events-t+1)
    practical = (t >= .85*events) & (recall_floor >= .70) & ((t+f)<=.80*n)
    enriched = hypergeom.sf(t-1,n,events,t+f) <= .05
    return dict(sensitivity=sensitivity,specificity=specificity,
                utility=float(mass[practical].sum()),utility_and_enrichment=float(mass[practical & enriched].sum()))


def identity():
    rng = np.random.default_rng(SEED)
    X = rng.normal(size=(98,6))
    y = (rng.random(len(X)) < expit(-1.25*X[:,0]+2*X[:,1])).astype(float)
    X = np.column_stack([np.ones(len(X)),X])

    def fit(c, bound):
        def loss(w):
            eta = X @ w
            ridge = np.r_[0,w[1:]]/c
            return (np.logaddexp(0,eta)-eta*y).sum()+w@ridge/2, X.T@(expit(eta)-y)+ridge
        bounds = [(None,None)]*X.shape[1]
        if bound:
            bounds[2] = (0,None)
        res = minimize(loss,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",bounds=bounds,
                       options={"ftol":1e-14,"gtol":1e-7,"maxls":60})
        if not res.success:
            raise RuntimeError(res.message)
        return res.x

    result = []
    for c in [.01,.1,1,10]:
        u,v = fit(c,False), fit(c,True)
        delta = float(np.max(np.abs(expit(X@u)-expit(X@v))))
        assert u[2]>0 and delta < 1e-6
        result.append(dict(C=c,free_deficit=float(u[2]),max_probability_gap=delta))
    return result


def run():
    designs = []
    for n,events in [(50,15),(60,27),(75,34),(75,45),(75,55)]:
        wins = sign_wins(n)
        assert binom.sf(wins-1,n,.5)<=.05 < binom.sf(wins-2,n,.5)
        designs.append(dict(n=n,events=events,min_margin_wins=wins,
            max_accurate_cases_for_margin_success=n-wins,
            alternatives=[exact_policy(n,events,a,b) for a,b in [
                (.7,.3),(.85,.6),(.90,.55),(.95,.65),(.98,.8),(.99,.95)]]))
    # A synthetic oracle predicts every outcome exactly, giving the largest possible individual gain.
    # If baseline loss is <= margin, even this oracle cannot win that individual.
    scenarios = []
    for distance in [.05,.10,.14,.15,.20,.30]:
        scenarios.append(dict(distance_from_label=distance,oracle_gain=distance**2,
                              can_count_as_win=distance**2>MARGIN))
    return dict(scope="Artificial regression fixture and exact hypothetical operating scenarios only",
        seed=SEED,margin=MARGIN,baseline_error_ceiling_for_unwinnable_case=MARGIN**.5,
        constraint_inactive=identity(),oracle_scenarios=scenarios,
        design=designs,assumptions="Conditional on fixed event count, independent Bernoulli referrals within class. Power excludes training and threshold uncertainty.",
        caution="No assertion of attainable patient performance. The exact sign test addresses the frequency of above-margin wins, not the mean gain.")


if __name__=="__main__":
    report=run()
    out=ROOT/"output/trackA_a23_design_stress.json"
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["constraint_inactive"],report["design"][2])
