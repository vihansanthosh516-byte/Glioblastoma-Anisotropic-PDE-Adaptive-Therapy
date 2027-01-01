exec(open("room.py").read().split("le=np.log2(E+1)")[0])
le=np.log2(E+1)
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score
var=le.var(1).sort_values(ascending=False).index[:2000]
X=le.loc[var].T.values
def lab(g,withdel=True):
    return np.array([int(c in mut[g] or (withdel and g in C[c].index and C[c].loc[g]["max_copy_number"]==0)) for c in cases])
res={}
for name,y in [("PTEN_mut_or_homdel",lab("PTEN")),("TP53_mut",lab("TP53",False)),("RB1_mut_or_homdel",lab("RB1")),("NF1_mut_or_homdel",lab("NF1")),("PIK3R1_or_PIK3CA_mut",np.maximum(lab("PIK3R1",False),lab("PIK3CA",False)))]:
    a=[]
    for tr,te in RepeatedStratifiedKFold(n_splits=5,n_repeats=3,random_state=1).split(X,y):
        mu,sd=X[tr].mean(0),X[tr].std(0)+1e-9
        m=LogisticRegression(C=0.05,max_iter=3000).fit((X[tr]-mu)/sd,y[tr])
        a.append(roc_auc_score(y[te],m.decision_function((X[te]-mu)/sd)))
    res[name]=(int(y.sum()),round(float(np.mean(a)),3))
    print(name,res[name],flush=True)
