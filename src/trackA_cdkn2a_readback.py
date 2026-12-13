"""Read-only verification of A23-R scoring from the single run's frozen probability and label arrays.
Never reads molecular payloads. No fitting or cutoff search.
"""
from hashlib import sha256
from math import comb
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binomtest

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"output"


def verify(cache):
    location=OUT/"trackA_a23_confirmation"
    result=json.loads((location/"aggregate.json").read_text())
    opening=json.loads((location/"opened.json").read_text())
    sealed=json.loads((location/"predicted.json").read_text())
    selection=json.loads((OUT/"trackA_a23_release/policy.json").read_text())
    def require(x):
        if not x:
            raise ValueError("A23-R independent verification failed")
    require(opening["started_utc"] < sealed["predicted_utc"] <= result["finished_utc"])
    require(opening["release"]==result["release"])
    require(opening["lock_sha"]==sha256((OUT/"trackA_a23_release/lock.json").read_bytes()).hexdigest())
    inputs=cache/"a23-once"
    with np.load(inputs/"probabilities.npz",allow_pickle=False) as f:
        ids=f["rna_ix"]
        scores={name:f[name] for name in f.files if name!="rna_ix"}
    h=sha256()
    for name in sorted(scores):
        h.update(name.encode())
        h.update(scores[name].astype("<f8").tobytes())
    require(h.hexdigest()==result["scores_sha256"]==sealed["prediction_digest"])
    with np.load(inputs/"labels.npz",allow_pickle=False) as f:
        label_ids=f["ix"]
        y=f["y"]
    require(len(set(ids))==len(ids) and len(set(label_ids))==len(label_ids))
    index=[ids.tolist().index(v) for v in label_ids]
    n=len(y)
    positive=int(sum(y))
    require(selection["winner"]==result["primary"] and n==result["n"] and positive==result["events"])
    prob=scores[result["primary"]]
    p=prob[index]
    threshold=selection["primary_cut"]
    called=p>=threshold
    referrals=int(sum(called))
    hits=int(sum(y[called]))
    false=referrals-hits
    # Combinatorial upper tail for an equally large random subset.
    tail=sum(comb(positive,j)*comb(n-positive,referrals-j)
             for j in range(hits,min(referrals,positive)+1))/comb(n,referrals)
    bound=binomtest(hits,positive,alternative="greater").proportion_ci(.95,method="exact").low
    expected=result["primary_operating"]
    require(abs(tail-expected["exact_random_order_p"])<=max(tail*1e-10,1e-100))
    require(abs(bound-expected["lower95"])<1e-10)
    require(hits==expected["true_positive"] and false==expected["false_positive"] and
            positive-hits==expected["missed"] and n-referrals==expected["avoided"])
    independently_passed=bool(n>=50 and min(positive,n-positive)>=15 and
        hits/positive>=.85 and bound>=.7 and referrals/n<=.8 and hits/positive-referrals/n>=.15 and tail<=.05)
    require(independently_passed==result["primary_pass"])
    require(int(sum(prob>=threshold))==result["all_rna_workload"]["referred"])
    require(set(scores)==set(result["methods"])==set(selection["cuts"]))
    paired={}
    checks=0
    for method,vector in scores.items():
        s=vector[index]
        entry=result["methods"][method]
        require(abs(sum((a-b)**2 for a,b in zip(s,y))/n-entry["brier"])<1e-12)
        pos=s[y==1]
        neg=s[y==0]
        concordance=sum(int(a>b)+.5*int(a==b) for a in pos for b in neg)/(len(pos)*len(neg))
        require(abs(concordance-entry["roc_auc"])<1e-12)
        for policy,t in selection["cuts"][method].items():
            item=entry[policy]
            if t is None:
                require(item is None)
                continue
            flagged=s>=t
            require(sum(flagged)==item["referrals"] and sum(y[flagged])==item["true_positive"])
            if policy=="guarded":
                def count(mask):
                    return int(np.count_nonzero(mask))
                paired[method]=dict(both_hits=count(called & flagged & (y==1)),
                    primary_only_hits=count(called & ~flagged & (y==1)),
                    other_only_hits=count(~called & flagged & (y==1)),
                    neither_hits=count(~called & ~flagged & (y==1)),
                    primary_only_false=count(called & ~flagged & (y==0)),
                    other_only_false=count(~called & flagged & (y==0)),
                    max_abs_score_difference_all_rna=float(np.max(np.abs(vector-prob))))
            checks+=1
    return dict(scope="Independent arithmetic on the already frozen predictions and labels. No molecular reread.",
        release=result["release"],digest_verified=True,chronology_verified=True,primary=result["primary"],
        n=n,events=positive,referred=referrals,detected=hits,missed=positive-hits,false_positive=false,
        avoided=n-referrals,random_order_exact_p=tail,recall_lower=bound,pass_reproduced=independently_passed,
        all_method_brier_and_auc_checks=len(scores),frozen_referral_tables_checked=checks,
        descriptive_guarded_overlap=paired)


if __name__=="__main__":
    data=verify(Path(sys.argv[1]))
    print(data['pass_reproduced'],data['descriptive_guarded_overlap']['genome'])
    (OUT/"trackA_a23_readback.json").write_text(json.dumps(data,indent=2)+"\n")
