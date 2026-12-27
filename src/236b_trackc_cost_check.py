import json,sys,numpy as np
from scipy import stats
d=json.load(open(sys.argv[1]))
W=d["worlds"]; costs=list(W[0]["diff"].keys()); rivals=list(W[0]["diff"][costs[0]].keys())
t=stats.t.ppf(1-0.025/10,len(W)-1)
for c in costs:
    lows=[]
    for r in rivals:
        x=np.array([w["diff"][c][r] for w in W]); lo=x.mean()-t*x.std(ddof=1)/np.sqrt(len(x)); lows.append((lo,r,x.mean()))
    lo,r,m=min(lows); print(f"cost {c}: all pass={all(l[0]>0 for l in lows)}  weakest {r} mean {m:.2f} bound {lo:.2f}")
