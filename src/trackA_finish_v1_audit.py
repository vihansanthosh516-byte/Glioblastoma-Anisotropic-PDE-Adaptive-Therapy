"""Algebraic controls and split-size feasibility. No new training, scoring or test data."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import json
import math

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"output"


def moments(patterns, factors):
    means=[]
    for g,weights in enumerate(factors):
        means.append(sum(weights[r[g]] for r in patterns)/len(patterns))
    joint=sum(math.prod(a[s] for a,s in zip(factors,r)) for r in patterns)/len(patterns)
    return joint,math.prod(means)


def counterexamples():
    correlated=[(0,0),(1,1)]
    independent=[(0,0),(0,1),(1,0),(1,1)]
    a=[F(1),F(1,2)]
    constant=[F(3,4),F(3,4)]
    examples=[]
    for name,patterns,factors in [
        ("factorized",independent,[a,a]),
        ("duplicate label with constant compatibility",correlated,[a,constant]),
        ("nonconstant cancellation",[(0,0),(1,1),(2,2)],
         [[F(1,4),F(1,2),F(3,4)],[F(3,4),F(1,4),F(3,4)]]),
        ("duplicate labels informative compatibility",correlated,[a,a])]:
        j,i=moments(patterns,factors)
        p00=F(patterns.count((0,0)),len(patterns))
        prod=math.prod(F(sum(p[g]==0 for p in patterns),len(patterns)) for g in range(2))
        examples.append(dict(name=name,p00=str(p00),marginal_product_00=str(prod),
            joint=str(j),independent_weights=str(i),log_contrast=math.log(j/i),
            compatibilities=[[str(w) for w in g] for g in factors],patterns=patterns))
    assert [e["joint"]==e["independent_weights"] for e in examples]==[True,True,True,False]
    assert [e["p00"]==e["marginal_product_00"] for e in examples]==[True,False,False,False]
    return examples


def basis_check():
    # Feature order (I,J,G) versus (I,J-I,G). Use centered features before scaling.
    # With positive scale factors, beta = diag(s_old) A diag(1/s_new) gamma.
    old=[F(3),F(4),F(5)]
    new=[F(3),F(2),F(5)]
    gamma=[F(3,2),F(1,2),F(1)]
    beta=[old[0]*(gamma[0]/new[0]-gamma[1]/new[1]),
          old[1]*gamma[1]/new[1],old[2]*gamma[2]/new[2]]
    def penalty(x):return sum(a*a for a in x)/2
    restored=[new[0]*(beta[0]/old[0]+beta[1]/old[1]),
              new[1]*beta[1]/old[1],new[2]*beta[2]/old[2]]
    n=0
    for i in range(-5,6):
        for j in range(-5,6):
            for g in [-4,0,4]:
                left=sum(x*b/s for x,b,s in zip([i,j,g],beta,old))
                right=sum(x*b/s for x,b,s in zip([i,j-i,g],gamma,new))
                assert left==right
                n+=1
    assert restored==gamma and penalty(beta)!=penalty(gamma)
    return dict(centered_vectors=n,matched_logits=n,example_scales_IJG=list(map(str,old)),
        example_scales_I_difference_G=list(map(str,new)),gamma=list(map(str,gamma)),beta=list(map(str,beta)),
        isotropic_penalties=dict(difference_basis=str(penalty(gamma)),original_basis=str(penalty(beta))),
        transformed_original_penalty=str(penalty(restored)),max_logit_error_exact=0,
        interpretation="Feature spans agree. Changing the isotropic penalty can change the fit. Transforming the penalty restores the same objective when scales are nonzero.")


def split_design(counts):
    # Abstract rows in class order. Balanced within each class, rotate remainder.
    # No biological covariates or real patient assignments used.
    ans=[]
    for depth,(k,role) in enumerate([(5,"outer evaluation"),(4,"recalibration"),(4,"fusion"),(4,"base tuning")],1):
        designs=[counts] if depth==1 else new
        new=[]
        val=[]
        for n in designs:
            offset=0
            folds=[[0]*len(n) for _ in range(k)]
            for g,num in enumerate(n):
                for i in range(num):folds[(i+offset)%k][g]+=1
                offset=(offset+num)%k
            for f in folds:
                remainder=tuple(a-b for a,b in zip(n,f))
                assert sum(f)>0 and min(remainder)>0
                val.append(f)
                new.append(remainder)
        ans.append(dict(depth=depth,role=role,partitions=k,fits=len(new),
                        min_train_classes=list(map(min,zip(*new))),max_train_classes=list(map(max,zip(*new))),
                        min_train_n=min(map(sum,new)),min_validation_classes=list(map(min,zip(*val))),
                        heldout_folds_without_mixed=sum(v[2]==0 for v in val)))
    return ans


def run():
    f=OUT/"trackA_finish_boundaries.json"
    x=json.loads(f.read_text("utf8"))
    s=x["state_counts"]["CDKN2A"]
    counts=[s["Z"],s["R"],s["M0"]+s["M1+"]]
    assert sum(counts)==x["specimens"]
    z=split_design(counts)
    assert z[0]['fits']==5 and z[-1]['fits']==320
    return dict(stage="Draft v1 falsification. No patient data used. No fit. No validation.",
       source=f.name,source_sha256=sha256(f.read_bytes()).hexdigest(),
       mathematical_examples=counterexamples(),ridge=basis_check(),counts_Z_R_M=counts,
       nested_counts_Z_R_M=z,
       limits="Deterministic class-balanced planning scenario, not recorded patient splits. Adequate counts do not establish identifiability, site balance or predictive quality. Large shifts or filtering can further reduce counts.",
       decision="Retire v1 joint-minus-independent fusion as a standalone novelty claim.")


if __name__=="__main__":
    path=OUT/"trackA_finish_v1_audit.json"
    info=run()
    path.write_text(json.dumps(info,indent=2)+"\n","utf8")
    assert json.loads(path.read_text("utf8"))==json.loads(json.dumps(info))
    print(info['ridge'])
    print(info['nested_counts_Z_R_M'])
