"""Pre-plan arithmetic only. No fitting, recomputed scores or new cohort access.

Check an exhaustive toy decision example and the ceiling on opportunities in saved
A23-R discovery folds. The oracle selects checks AFTER knowing all labels.
"""
import hashlib
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations,product
from pathlib import Path
import sys
import numpy as np
from sklearn.model_selection import StratifiedKFold

from trackA_a23_rna import roster, verified
from trackA_a23_labels import decode
from trackA_a23_decision import SEED

OUT=Path(__file__).resolve().parents[1]/'output'
def read(name):
    return json.loads((OUT/('trackA_a23_'+name+'.json')).read_text('utf8'))

def toy():
    # C={c1,c2}, containing a confirmed loss and a retained case.
    # B1={a,w}, B2={b,w}. Each rival needs >1 confirmed loss to win.
    prob={'a':(88,10,2),'b':(88,10,2),'w':(45,45,10)}
    draws='NPM'  # retained, confirmed loss, unresolved
    def verdict(obs):
        bounds=[]
        for competitor in ('aw','bw'):
            lower=sum(obs.get(k)=='P' for k in competitor)-1
            upper=sum(obs.get(k)!='N' for k in competitor)-1
            bounds.append((lower,upper))
        low=max(x[0] for x in bounds)
        high=max(x[1] for x in bounds)
        possible=[]
        for raw in product('NP',repeat=3):
            truth=dict(zip(prob,raw))
            if all(v=='M' or truth[k]==v for k,v in obs.items()):
                possible.append(max(sum(truth[k]=='P' for k in rival)-1 for rival in ('aw','bw')))
        assert (low,high)==(min(possible),max(possible))
        return 'accept' if high<=0 else 'reject' if low>0 else 'inconclusive'
    worlds=[]
    for raw in product(draws,repeat=3):
        p=Fraction(1)
        state=dict(zip(prob,raw))
        for k,v in state.items():p*=Fraction(prob[k][draws.index(v)],100)
        worlds.append((state,p))
    assert sum(p for _,p in worlds)==1
    results=[]
    for first in prob:
        for choices in product([k for k in prob if k!=first],repeat=3):
            policy=dict(zip(draws,choices))
            score=Counter()
            for state,p in worlds:
                second=policy[state[first]]
                score[verdict({first:state[first],second:state[second]})]+=p
            assert sum(score.values())==1
            results.append(dict(first=first,second=policy,static=len(set(choices))==1,
                                conclusive=float(1-score['inconclusive']),accept=float(score['accept']),reject=float(score['reject'])))
    def best(rows):return max(rows,key=lambda r:r['conclusive'])
    out=dict(weights_percent=prob,states='N retained, P positive, M indeterminate',candidate_positive=1,
             rivals=['aw','bw'],worlds=len(worlds),policies=len(results),max_assays_after_first_batch=2,
             best_fixed=best(x for x in results if x['static']),best_adaptive=best(results),
             best_after_myopic_start=best(x for x in results if x['first']=='w'),all_policies=results)
    assert out['best_adaptive']['conclusive']>out['best_fixed']['conclusive']>out['best_after_myopic_start']['conclusive']
    return out

def discovery(cache):
    qc=read('discovery_qc')
    pinned=read('selection')
    folder=cache/('folds-'+qc['label_digest'][:14])
    scores=folder/'all_oof.npz'
    assert hashlib.sha256(scores.read_bytes()).hexdigest()==pinned['all_oof_digest']
    targets=[]
    for i,f in enumerate(roster()):
        p=cache/'dna-dev'/f['dna']['uuid']
        assert verified(p,f['dna'])
        call=decode(p)[0]
        if call in ('zero','one','two','retained'):targets.append((i,int(call=='zero')))
        else:assert call=='mixed'
    assert hashlib.sha256(np.asarray(targets,dtype='<i8').tobytes()).hexdigest()==qc['label_digest']
    y=np.array([outcome for i,outcome in targets])
    with np.load(scores,allow_pickle=False) as archive:
        rankers={k:archive[k] for k in archive.files}
    assert all(a.shape==y.shape and np.isfinite(a).all() for a in rankers.values())
    # Use one outer fold per pseudo-archive. Each sample in a group is
    # scored by the same set of fits, none trained on members of that group.
    cv=StratifiedKFold(5,shuffle=True,random_state=SEED)
    folds=[te for _,te in cv.split(np.arange(len(y)),y)]
    assert min(map(len,folds))>=16
    def inspect(rows,base):
        # Row order is a shared tie-break. Random permutations are generated blind.
        lists={name:set(np.argsort(-v[rows],kind='stable')[:8]) for name,v in rankers.items()}
        C=lists[base]
        rivals=[v for k,v in lists.items() if k!=base and v!=C]
        win={j for j,i in enumerate(rows) if y[i]}
        def settled(A):
            return all(len(B-C)-len(((B-C)&A)-win)<=len((C-B)&win) for B in rivals) or any(
                    len((B-C)&A&win)>len((C-B)&win) for B in rivals)
        if settled(set()):return 'initial'
        # Simple overlap count, using only membership and known core labels.
        audit=set()
        for _ in range(3):
            active=[B for B in rivals if len(B-C)-len(((B-C)&audit)-win)>len((C-B)&win)]
            idx=max(sorted(set(range(16))-C-audit),key=lambda j:sum(j in B for B in active))
            audit.add(idx)
            if settled(audit):return 'greedy'
        if any(settled(set(A)) for A in combinations(set(range(16))-C,3)):return 'oracle_only'
        return 'impossible'
    seed=728491
    rng=np.random.default_rng(seed)
    groups=[rng.permutation(f)[:16] for f in folds for _ in range(400)]
    counts={k:Counter(inspect(x,k) for x in groups) for k in ['constrained','genome','cnape','trio']}
    return dict(cohort='PDC000204 discovery only',label_digest=qc['label_digest'],scores_digest=pinned['all_oof_digest'],
                n=len(y),excluded_mixed=qc['excluded'],fold_sizes=list(map(len,folds)),panels=len(groups),
                seed=seed,cv_seed=SEED,size=16,priority=8,extra_assays=3,regret_tolerance=0,
                comparisons=list(rankers),counts=counts,
                oracle_ceiling_gain_over_overlap={k:v['oracle_only']/len(groups) for k,v in counts.items()},
                warning='Reused panels, not independent replicates. Historical discovery scores exclude mixed. Group sizes and budget are design probes, not an observed archive constraint. The oracle uses unavailable labels to find the best possible subset and is not a usable policy.')
if __name__=='__main__':
    report=dict(toy=toy(),opportunity=discovery(Path(sys.argv[1])),assays_from_confirmation=False,
                status='Exploratory design diagnostic only. No new classifier or production policy fit.')
    (OUT/'trackA_finish_opportunity.json').write_text(json.dumps(report,indent=2)+'\n','utf8')
    print(report['toy']['best_adaptive'],report['toy']['best_fixed'],report['toy']['best_after_myopic_start'])
    print(report['opportunity']['counts'])
