"""A23-P single-use runner: frozen three-gene CDKN2A-loss rule on CPTAC non-brain tumours (STAR counts + AscatNGS).
Rules: paper/trackA_pancan_prereg_LOCKED_2026-12-30.md. Nothing is fitted here.
    python src/trackA_pancan_test.py CACHE RIVAL_CACHE lock | verify | fetch | once"""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import json,platform,subprocess,sys,traceback
from importlib import metadata
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import logit
from scipy.stats import beta,hypergeom
from sklearn.metrics import average_precision_score,brier_score_loss,roc_auc_score
from sklearn.mixture import GaussianMixture
from trackA_a23_apply import RELEASE,panel,score_digest
from trackA_a23_confirm import digest,git
from trackA_a23_elastic_folds import apply_elastic
from trackA_a23_labels import decode
from trackA_a23_rcane import artifact,checked
from trackA_a23_rna import ROOT,parse_star,require,verified
from trackA_pancan_dev import bundle

RECORD=ROOT/"output/trackA_pancan_test"; LOCKFILE=RECORD/"lock.json"; OPENED=RECORD/"opened.json"; RESULT=RECORD/"aggregate.json"
MANIFEST=ROOT/"output/trackA_pancan_manifest.json"; MODEL=ROOT/"output/trackA_pancan_release/model.json"
PROTOCOL=ROOT/"paper/trackA_pancan_prereg_LOCKED_2026-12-30.md"
PAIRS_SHA="995d13f588c2a6cf45c2ddb260751c21321671208b1294142bae19a562194123"
RIVAL_FILES=("checkpoint.range","edge","tail","gene_names_in_segments.csv","model/model_architecture.py","model/utils_model.py")
FLOOR=15; SEED=20261230

def now(): return datetime.now(timezone.utc).isoformat()
def rel(p): return p.relative_to(ROOT).as_posix()
def rows(): return json.loads(MANIFEST.read_text())["cohorts"]["pancan"]["files"]
def write_once(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    text=json.dumps(value,indent=1,allow_nan=False,default=lambda o:o.item())+"\n"
    with path.open("x",encoding="utf-8") as f: f.write(text)

def site(r):
    s,d=r["primary_site"],r["disease_type"]
    if s=="Bronchus and lung": return "lung squamous" if d.startswith("Squamous") else "lung adeno"
    if d.startswith("Squamous"): return "head and neck"
    return {"Uterus, NOS":"uterus","Kidney":"kidney","Skin":"skin melanoma","Stomach":"stomach","Pancreas":"pancreas"}[s]
RCANE_TYPE={"lung squamous":"LUSC","lung adeno":"LUAD","head and neck":"HNSC","uterus":"UCEC","kidney":"KIRC","skin melanoma":"SKCM","stomach":"STAD","pancreas":"PAAD"}

def lockdata(rival):
    m=json.loads(MANIFEST.read_text()); require(m["manifest_sha256"]==PAIRS_SHA and len(rows())==1318,"Wrong patient list")
    a23=json.loads((RELEASE/"lock.json").read_text())
    for k,h in a23["sha256"].items():
        if k.startswith("output/trackA_a23_release/"): require(digest(ROOT/k)==h,"Frozen rival changed "+k)
    for k in RIVAL_FILES: require(digest(rival/k)==a23["cache_sha256"][k],"RCANE file differs "+k)
    files=[MANIFEST,MODEL,PROTOCOL,RELEASE/"lock.json",*sorted((ROOT/"src").glob("trackA_a23_*.py")),*sorted((ROOT/"src").glob("trackA_pancan_*.py"))]
    return dict(pairs_sha256=PAIRS_SHA,patients=1318,rule="Frozen trio score >= frozen cutoff. One run. No refit or new cutoff.",
        python=platform.python_version(),libraries={k:metadata.version(k) for k in("numpy","scipy","pandas","scikit-learn","torch","torch-geometric")},
        rcane_sha256={k:a23["cache_sha256"][k] for k in RIVAL_FILES},sha256={rel(p):digest(p) for p in files})
def check(rival):
    require(not OPENED.exists() and not RESULT.exists(),"Already opened")
    require(json.loads(LOCKFILE.read_text())==lockdata(rival),"Locked component changed")
    c=git("log","-1","--format=%H","--",rel(LOCKFILE)); require(len(c)==40,"Uncommitted lock"); b=git("rev-parse","--abbrev-ref","HEAD")
    git("fetch","origin",b); git("merge-base","--is-ancestor",c,"origin/"+b); require(not git("status","--porcelain"),"Use a clean checkout"); return c,b
def fetch(folder,rs):
    """Checksums only. Nothing is decoded."""
    folder.mkdir(parents=True,exist_ok=True)
    def chunk(i):
        need=[r[k] for r in rs[i:i+8] for k in("rna","dna") if not verified(folder/r[k]["uuid"],r[k])]
        if need:
            for u,c in bundle(need).items(): (folder/u).write_bytes(c)
    with ThreadPoolExecutor(6) as p:
        for n,_ in enumerate(p.map(chunk,range(0,len(rs),8)),1):
            if n%20==0: print(n*8,"patients verified",flush=True)
def ready(folder,rs):
    with ThreadPoolExecutor(8) as p: require(all(p.map(lambda s:verified(folder/s["uuid"],s),[r[k] for r in rs for k in("rna","dna")])),"Missing or corrupt sealed file")

def rcane(rival,genes,logx,kinds):
    import torch
    for k in("model/model_architecture.py","model/utils_model.py"): checked(rival,k)
    if str(rival) not in sys.path: sys.path.insert(0,str(rival))
    from model.utils_model import prepare_masking,prepare_graphs_by_cohorts
    import io
    if not hasattr(rcane,"m"):
        torch.set_num_threads(2); rcane.m=torch.load(artifact(rival,"checkpoint.range","20241017"),map_location="cpu",weights_only=False).eval()
        rcane.e=torch.load(artifact(rival,"edge","edge_indices"),map_location="cpu",weights_only=True)
        names=np.loadtxt(io.BytesIO(checked(rival,"gene_names_in_segments.csv")),delimiter=",",dtype=str); rcane.seg,=np.where(names=="CDKN2A")[0]
        look={g:k for k,g in enumerate(genes.gene_name) if isinstance(g,str)}
        for g in genes.gene_name[genes.gene_name.duplicated(False)]: look.pop(g,None)
        rcane.ix=np.array([look.get(g,-1) for g in names.ravel()]).reshape(names.shape); rcane.miss=torch.tensor(rcane.ix<0)
    m=rcane.m; types=list(m.cancer_types); out=[]
    for i in range(0,len(logx),4):
        a=torch.as_tensor(logx[i:i+4][:,rcane.ix],dtype=torch.float32).contiguous(); a[:,rcane.miss]=0
        c=torch.tensor([types.index(k) for k in kinds[i:i+4]],dtype=torch.int64)
        g=[prepare_graphs_by_cohorts(c,[rcane.e[s][t] for t in m.cancer_types],"cpu") for s in("positive","negative")]
        with torch.inference_mode(): out.append(m(a,c,*g,prepare_masking(a,rcane.miss,0.,"cpu"))[:,rcane.seg].numpy().copy())
    return -np.concatenate(out).astype(float)          # lower predicted copy number = higher risk

def predict(folder,rs,rival):
    genes=pd.read_csv(RELEASE/"genes.tsv",sep="\t",index_col=0); model=json.loads(MODEL.read_text()); good=[]; why={}; parts=[]
    def read(r):
        try:
            f,tag=parse_star(folder/r["rna"]["uuid"]); f=f.reindex(genes.index); x=f.tpm_unstranded.to_numpy(float); c=f.unstranded.to_numpy(float)
            if tag!="# gene-model: GENCODE v36": return "annotation",None
            if not np.isfinite(x).all() or (x<0).any() or abs(x.sum()-1e6)>=1e4 or c.sum()<=0: return "normalization",None
            return None,np.log2(1+x)
        except (ValueError,KeyError,UnicodeDecodeError) as e: return "unreadable "+type(e).__name__,None
    with np.load(RELEASE/"elastic_fit.npz",allow_pickle=False) as z: frozen={k:z[k] for k in z.files}
    for i in range(0,len(rs),48):
        with ThreadPoolExecutor(4) as p: got=list(p.map(read,rs[i:i+48]))
        for q,(e,_) in enumerate(got):
            if e: why[e]=why.get(e,0)+1
            else: good.append(i+q)
        k=[q for q,(e,_) in enumerate(got) if not e]
        if not k: continue
        L=np.stack([got[q][1] for q in k]); s={}
        for n in("trio","cdkn2a_alone"): m=model[n]; s[n]=L[:,genes.index.get_indexer(m["ids"])]@np.array(m["coef"])+m["intercept"]
        g={**panel(genes,L),**apply_elastic(frozen,L)}
        for n in("trio","constrained","cnape","genome"): s["gbm_"+n]=logit(np.clip(g[n],1e-12,1-1e-12))
        s["rcane"]=rcane(rival,genes,L,[RCANE_TYPE[site(rs[i+q])] for q in k]); parts.append(s)
        if (i//48)%5==0: print(i+len(got),"scored",flush=True)
    s={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}; require(all(np.isfinite(v).all() for v in s.values()),"Nonfinite score"); return s,np.array(good),why

def cp(k,n): return [float(beta.ppf(.025,k,n-k+1)) if k else 0.,float(beta.ppf(.975,k+1,n-k)) if k<n else 1.]
def oper(h,y):
    t,n,e,s=int(h[y].sum()),len(y),int(y.sum()),int(h.sum())
    return dict(n=n,losses=e,found=t,sent=s,false_sent=s-t,recall=t/e if e else None,recall_ci95=cp(t,e) if e else None,recall_lower95=(float(beta.ppf(.05,t,e-t+1)) if t else 0.) if e else None,sent_fraction=s/n,false_sent_fraction=(s-t)/(n-e) if n>e else None,precision=t/s if s else None)
def within(h,y,S):
    """Expected hits and exact p if the same number were sent at random inside each site."""
    pmf=np.ones(1); ex=0.
    for g in sorted(set(S)): m=S==g; n,e,s=int(m.sum()),int(y[m].sum()),int(h[m].sum()); pmf=np.convolve(pmf,hypergeom.pmf(np.arange(e+1),n,e,s)); ex+=e*s/n
    return ex,float(min(1.,pmf[int(h[y].sum()):].sum()))
def cut(s,equal,ref):
    g=GaussianMixture(2,covariance_type="tied" if equal else "full",n_init=10,random_state=0).fit(s[:,None]); a=np.argsort(g.means_[:,0]); m=g.means_[a,0]; w=g.weights_[a]
    if equal: return float(m.mean())
    v=g.covariances_.ravel()[a]
    if w.min()<max(3/len(s),.05) or (m[1]-m[0])/np.sqrt(v.mean())<1: return ref
    t=np.linspace(m[0],m[1],2001); f=lambda j:-.5*np.log(v[j])-(t-m[j])**2/(2*v[j]); c=np.where(np.diff(np.sign(f(1)-f(0))))[0]; return float(t[c[0]]) if len(c) else float(m.mean())
def sauc(s,y,S):
    n=d=0.
    for g in set(S):
        m=S==g; e=int(y[m].sum())
        if 0<e<m.sum(): w=e*(int(m.sum())-e); n+=w*roc_auc_score(y[m],s[m]); d+=w
    return n/d
def grade(s,y,S,allS,scores_all):
    model=json.loads(MODEL.read_text()); pol=json.loads((RELEASE/"policy.json").read_text())["cuts"]; H=s["trio"]>=model["trio"]["cutoff"]; o=oper(H,y); ex,p=within(H,y,S); o.update(site_expected_recall=ex/y.sum(),site_adjusted_excess=o["recall"]-ex/y.sum(),site_stratified_p=p)
    gates=dict(recall_ge_085=o["recall"]>=.85,lower95_ge_080=o["recall_lower95"]>=.80,sent_le_050=o["sent_fraction"]<=.50,excess_ge_015=o["site_adjusted_excess"]>=.15,p_le_005=p<=.05)
    fixed={"trio":model["trio"]["cutoff"],"cdkn2a_alone":model["cdkn2a_alone"]["cutoff"],**{"gbm_"+k:float(logit(pol[k]["guarded"])) for k in("trio","constrained","cnape","genome")}}
    sites={}
    for g in sorted(set(S)):
        m=S==g; e=int(y[m].sum()); ok=min(e,int(m.sum())-e)>=FLOOR; sites[g]=dict(evaluable=ok,**oper(H[m],y[m])); 
        if ok: sites[g]["auc"]={k:float(roc_auc_score(y[m],v[m])) for k,v in s.items()}
    methods={}; rng=np.random.default_rng(SEED); idx=[np.flatnonzero((S==g)&(y==c)) for g in sorted(set(S)) for c in(False,True)]; draws=[np.concatenate([rng.choice(i,len(i)) for i in idx if len(i)]) for _ in range(1000)]
    base=np.array([sauc(s["trio"][d],y[d],S[d]) for d in draws])
    for k,v in s.items():
        q=base if k=="trio" else np.array([sauc(v[d],y[d],S[d]) for d in draws]); r=dict(same_site_auc=float(sauc(v,y,S)),same_site_auc_ci95=np.percentile(q,[2.5,97.5]).tolist(),trio_minus_this_ci95=np.percentile(base-q,[2.5,97.5]).tolist(),pooled_auc=float(roc_auc_score(y,v)),average_precision=float(average_precision_score(y,v)))
        if k in fixed: r["fixed_cutoff"]=oper(v>=fixed[k],y)
        for nm,eq in(("mix",False),("bg14",True)):
            h=np.zeros(len(y),bool)
            for g in set(S): h[S==g]=v[S==g]>=cut(scores_all[k][allS==g],eq,fixed.get(k,np.inf))
            r[nm+"_per_site"]=oper(h,y)
        methods[k]=r
    pr=1/(1+np.exp(-s["trio"]))
    return dict(primary_operating=o,gates=gates,primary_pass=bool(all(gates.values())),sites=sites,evaluable_sites=sum(v["evaluable"] for v in sites.values()),evaluable_sites_recall_ge_085=sum(v["evaluable"] and v["recall"]>=.85 for v in sites.values()),trio_brier=float(brier_score_loss(y,pr)),trio_mean_probability=float(pr.mean()),observed=float(y.mean()),methods=methods)

def once(cache,rival,commit,branch,rs,folder):
    write_once(OPENED,dict(started_utc=now(),lock_commit=commit,scope="A23-P once only. CPTAC non-brain is spent for CDKN2A RNA rules from here."))
    git("add","--",rel(OPENED)); git("commit","-m","Track A: mark the one CPTAC pan-cancer run before decoding any value","--",rel(OPENED)); git("push","origin","HEAD:"+branch)
    work=cache/"pancan-once"; work.mkdir(exist_ok=False)
    try:
        s,good,why=predict(folder,rs,rival); np.savez(work/"scores.npz",good=good,**s); write_once(RECORD/"predicted.json",dict(predicted_utc=now(),scores_sha256=score_digest(s),rna_ok=len(good),rna_failures=why))
        def label(i):
            try: return decode(folder/rs[i]["dna"]["uuid"])[0]
            except (ValueError,UnicodeDecodeError): return "bad format"
        with ThreadPoolExecutor(8) as p: d=np.array(list(p.map(label,good)))
        S=np.array([site(rs[i]) for i in good]); use=np.isin(d,["zero","one","two","retained"]); y=d[use]=="zero"; np.savez(work/"labels.npz",status=d,good=good)
        disp={g:{k:int((d[S==g]==k).sum()) for k in sorted(set(d[S==g]))} for g in sorted(set(S))}
        out=dict(lock_commit=commit,finished_utc=now(),listed=len(rs),rna_failures=why,evaluable=int(use.sum()),losses=int(y.sum()),kept=int((~y).sum()),dna_by_site=disp,scores_sha256=score_digest(s),
                 notes=["AscatNGS whole-gene CDKN2A: min=copy=max=0 is loss, min>=1 is kept, anything else excluded.","Rivals are descriptive. gbm_* cutoffs were frozen on CPTAC GBM. RCANE used its own cancer-type input.","MIX and BG14 are re-implementations fitted on unlabelled scores within site."])
        if len(rs)-len(good)>.05*len(rs) or use.sum()<50 or min(y.sum(),(~y).sum())<FLOOR: out.update(primary_pass=False,stop="Not evaluable")
        else: out.update(grade({k:v[use] for k,v in s.items()},y,S[use],S,s))
        write_once(RESULT,out); print(out["losses"],out["kept"],out.get("primary_operating"),out.get("gates"),out["primary_pass"],flush=True)
    except BaseException as e:
        write_once(RECORD/"failure.json",dict(time_utc=now(),error=type(e).__name__,where=[Path(t.filename).name+"#"+str(t.lineno) for t in traceback.extract_tb(sys.exc_info()[2])])); raise

def main(cache,rival,op):
    if op=="lock": require(not OPENED.exists(),"Already opened"); write_once(LOCKFILE,lockdata(rival)); return print("Lock written")
    c,b=check(rival); print("Verified lock",c,flush=True); rs=rows(); folder=cache/"sealed-pancan"
    if op=="fetch": fetch(folder,rs); ready(folder,rs); print("All",2*len(rs),"files verified")
    elif op=="once": ready(folder,rs); once(cache,rival,c,b,rs,folder)
    else: require(op=="verify","Use lock, verify, fetch or once")
if __name__=="__main__": main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])
