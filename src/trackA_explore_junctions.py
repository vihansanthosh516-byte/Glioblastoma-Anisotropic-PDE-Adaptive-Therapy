# Exploratory, spent TCGA-GBM only. Public recount3/Snaptron junction counts. Non-GBM TCGA rows are dropped by project before counting.
import sys,json,csv
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
W=Path(sys.argv[1]); C=Path(sys.argv[2]); J=Path(sys.argv[3]); sys.path.insert(0,str(W/"src")); csv.field_size_limit(10**9)
import numpy as np
from scipy.stats import fisher_exact
from trackA_a23_labels import decode
from trackA_a23_apply import RELEASE
from trackA_tcga_transfer import rows
rs=rows(); h=lambda s:sha256(json.dumps(s,separators=(",",":")).encode()).hexdigest()
sm={}; n=0
with open(J/"tcga.samples",encoding="utf-8",errors="replace") as f:
    r=csv.reader(f,delimiter="\t",quoting=csv.QUOTE_NONE); H=next(r); a,b,p=H.index("rail_id"),H.index("tcga_barcode"),H.index("gdc_cases.project.project_id")
    for q in r:
        if len(q)>p and q[p]=="TCGA-GBM": sm[q[a]]=q[b]
print("GBM runs in recount3",len(sm),"primary",sum(v[13:15]=="01" for v in sm.values()))
key={}
for i,q in enumerate(rs): key[q["specimen_sha256"]]=i; 
def loc(bc):
    if bc[13:15]!="01": return None
    for L in (16,):
        if h(bc[:L]) in key: return key[h(bc[:L])],L
m={k:loc(v) for k,v in sm.items()}; print("matched by length",{L:sum(1 for v in m.values() if v and v[1]==L) for L in(12,15,16,20)})
run=defaultdict(list)
for k,v in m.items():
    if v: run[v[0]].append(k)
lab={i:decode(C/"sealed-tcga"/rs[i]["dna"]["uuid"])[0] for i in run}; ver={i:rs[i]["rna"]["workflow_version"][:4] for i in run}
z=np.load(C/"tcga-once/probabilities.npz"); hit=z["constrained"]>=json.loads((RELEASE/"policy.json").read_text())["primary_cut"]
print("patients",len(run),{x:(sum(1 for i in run if lab[i]=="zero" and ver[i]==x),sum(1 for i in run if lab[i]!="zero" and ver[i]==x)) for x in set(ver.values())})
def load(n):
    out=[]
    for l in open(J/n,encoding="utf-8"):
        q=l.rstrip("\n").split("\t")
        if q[0].startswith("Data"): continue
        out.append((int(q[3]),int(q[4]),q[6],q[7],{t.split(":")[0]:int(t.split(":")[1]) for t in q[12].strip(",").split(",") if t}))
    return out
T=load("tcgav2.jx"); G={(a,b):len(s) for a,b,_,_,s in load("gtexv2.jx")}
A,B=21967752,21995301
sp=[(a,b,st,an,s) for a,b,st,an,s in T if a<A and b>B]; print("TCGA junctions spanning all CDKN2A",len(sp),"GTEx",sum(a<A and b>B for a,b in G))
r2i={k:i for i,v in run.items() for k in v}
pat=defaultdict(int); patc=defaultdict(int); per=[]
for a,b,st,an,s in sp:
    got=defaultdict(int)
    for k,c in s.items():
        if k in r2i: got[r2i[k]]+=c
    g=G.get((a,b),0)
    for i,c in got.items():
        pat[i]+=c
        if g<=5: patc[i]+=c
    if got: per.append((len(got),sum(lab[i]=="zero" for i in got),sum(got.values()),a,b,st,an[:20],g))
Z=[i for i in run if lab[i]=="zero"]; N=[i for i in run if lab[i]!="zero"]
for nm,d in (("any spanning",pat),("spanning, seen in <=5 GTEx runs",patc)):
    for t in (1,2,3,5):
        x,y=sum(d[i]>=t for i in Z),sum(d[i]>=t for i in N); print(f"{nm:34s} reads>={t}: losses {x}/{len(Z)} non-losses {y}/{len(N)} p={fisher_exact([[x,len(Z)-x],[y,len(N)-y]])[1]:.2g}")
miss=[i for i in Z if not hit[i]]; print("frozen-rule misses available",len(miss),"with spanning>=2",sum(pat[i]>=2 for i in miss),"cancer-only>=2",sum(patc[i]>=2 for i in miss))
print("non-loss carriers (cancer-only>=2):",[(lab[i],patc[i]) for i in N if patc[i]>=2])
print("top junctions: patients, losses, reads, start,end,strand,annot,GTExruns"); [print(*x) for x in sorted(per,reverse=True)[:25]]
