"""Ways to make one answer from several runs of rowfix (all correct tables together, and each lab alone). Used GPL570 tables of tests 4 to 7 only, small tables of 1,000 rows.
run        repairs with the pool and with each single lab, and keeps every answer (slow; can go on where it stopped)
compare    scores the ways to choose, output/rowfix_choose_2026-12-31.json"""
import json
import os
import pickle
import sys
from pathlib import Path

import rowfix_test7 as R, numpy as np, rowfix as W
from concurrent.futures import ProcessPoolExecutor
T=R.T
O=str(R.T.ROOT/'data/external/rowfix_choose'); os.makedirs(O,exist_ok=True)
new=[(R.D7,l.split('\t')[1]) for l in R.LIST.read_text().splitlines()[1:]]
def f(a):
    d,g,what,seed=a; fn=f"{O}/{g}_{what[:2]}.pkl"
    if os.path.exists(fn): return g
    s,who=R.S.study(d,g); L=[q for q in R.used() if q[1]!=g and R.S.study(*q)[1]!=who and not R.S.study(*q)[0]&s]
    A=[R.load(*L[i]) for i in np.random.default_rng(seed).permutation(len(L))[:10]]; ids,P,labs=W.pool(A)
    A=[q for q in A if len(q[0])>50000]; both=set(ids).intersection(*[set(q[0]) for q in A]); n0,X0=R.load(d,g); keep=[i for i,q in enumerate(n0) if q in both]; rng=np.random.default_rng(seed); out=[]
    k=[keep[i] for i in np.sort(np.argsort(-X0[keep].std(1))[:1000] if what=="most varying" else rng.choice(len(keep),1000,replace=False))]; n=[n0[i] for i in k]; X=X0[k]
    b=rng.permutation(len(ids)); pi=[ids[i] for i in b]; pp=(P[b],tuple(m[b] for m in labs)); S=[([q[0][i] for i in c],q[1][c]) for q in A for c in [rng.permutation(len(q[0]))]]
    for kind in T.SMALL:
        rows,bad=T.damage(kind,n,rng); r=[W.repair(X[rows],bad,pp[0],pi,sure=.8,labs=pp[1])]+[W.repair(X[rows],bad,q[1],q[0],sure=.8) for q in S]
        out.append((kind,[n[i] for i in rows],bad,[(q["name"],q["prob"],q["evidence"],q.get("fit"),q["agree"]) for q in r]))
    pickle.dump(out,open(fn,'wb')); return g


def sc(n,t): return [sum(a is not None and a==b for a,b in zip(n,t))/len(t),sum(a is not None and a!=b for a,b in zip(n,t))/len(t)]
cnt=lambda n:sum(a is not None for a in n)
def most(L): return max(L,key=lambda q:cnt(q[0]))[0]
def merge(L):
    L=sorted(L,key=lambda q:-cnt(q[0])); n=list(L[0][0]); s={a for a in n if a}
    for q in L[1:]:
        for i,a in enumerate(q[0]):
            if n[i] is None and a and a not in s: n[i]=a; s.add(a)
    return n
def vote(L,m=1.):  # per row: sum over runs; name with most votes, votes for minus votes against
    out=[]
    for r in zip(*[q[0] for q in L]):
        c={}
        for a in r:
            if a: c[a]=c.get(a,0)+1
        if not c: out.append(None); continue
        a=max(c,key=c.get); out.append(a if 2*c[a]>sum(c.values()) else None)
    s={}; 
    for i,a in enumerate(out):
        if a in s and a: out[i]=None
        elif a: s[a]=i
    return out
def veto(L):  # most names, but drop rows where a majority of the other runs that name the row say otherwise
    n=list(most(L)); v=vote(L)
    return [a if a==b or b is None else None for a,b in zip(n,v)]
M={"pool":lambda L:L[0][0],"one":lambda L:L[1][0],"most(pool,1)":lambda L:most(L[:2]),"most(pool,3)":lambda L:most(L[:4]),"most(all)":most,"most(singles)":lambda L:most(L[1:]),"merge(all)":merge,"vote(all)":vote,"veto(all)":veto,"merge+vote":lambda L:merge(L+[(vote(L),)])}


def compare():
    out={}
    for what in ("most varying","by chance"):
        D=[pickle.load(open(p,'rb')) for p in sorted(Path(O).glob(f"*_{what[:2]}.pkl"))]
        out[what]=dict(tables=len(D))
        for m,way in M.items():
            S=[{k:sc(way(L),t) for k,t,_,L in o} for o in D]
            v=np.array([np.mean([q[k] for k in T.FIX],0) for q in S]); one=np.array([np.mean([sc(L[1][0],t) for k,t,_,L in o if k in T.FIX],0) for o in D]); e=(v[:,0]-v[:,1])-(one[:,0]-one[:,1])
            out[what][m]=dict(right=v[:,0].mean(),wrong=v[:,1].mean(),higher_than_one_table=e.mean(),tables_lower_than_one_table=int((e<-.005).sum()),runs_over_5pct_wrong=int(sum(q[k][1]>.05 for q in S for k in T.FIX)),clean_worst_wrong=max(q["none"][1] for q in S),random_most_named=max(sum(q["random"]) for q in S))
    (T.ROOT/"output/rowfix_choose_2026-12-31.json").write_text(json.dumps(out,indent=1))
    print(json.dumps(out,indent=1))


if __name__=="__main__":
    if sys.argv[1]=="compare":
        compare()
    else:
        J=[(d,g,w,91000+100*i) for w in ("most varying","by chance") for i,(d,g) in enumerate(new+[q for q in R.used()])]
        with ProcessPoolExecutor(4) as ex:
            for _ in ex.map(f,J): pass
