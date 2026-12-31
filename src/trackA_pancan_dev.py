"""DEVELOPMENT data only: TCGA non-GBM primary tumours, open GDC STAR + ASCAT3. Never CPTAC.
    python src/trackA_pancan_dev.py CACHE list | fetch
Files are md5-checked in memory. Only model-gene TPM and the 9p21 DNA rows are kept, one npz per cancer."""
import io,json,sys,tarfile,time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5
from pathlib import Path
import numpy as np,pandas as pd,requests
ROOT=Path(__file__).resolve().parents[1]
PROJECTS="PAAD MESO ESCA SKCM BLCA LUSC HNSC LUAD STAD".split()
PURITY="4f277128-f793-4354-a13d-30cc7fe9f6b5"   # PanCanAtlas ABSOLUTE table, open on GDC
DNA={"ENSG00000147889":"CDKN2A","ENSG00000147883":"CDKN2B","ENSG00000099810":"MTAP"}
def eq(f,v): return {"op":"=","content":{"field":f,"value":v}}
def query(p,dt,wf):
    b={"size":5000,"fields":"file_id,file_size,md5sum,analysis.workflow_version,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.is_ffpe",
       "filters":{"op":"and","content":[eq("cases.project.project_id","TCGA-"+p),eq("data_type",dt),eq("analysis.workflow_type",wf),eq("access","open")]}}
    r=requests.post("https://api.gdc.cancer.gov/files",json=b,timeout=180); r.raise_for_status(); d=defaultdict(list)
    for h in r.json()["data"]["hits"]:
        s=[x for c in h["cases"] for x in c.get("samples",[]) if x["sample_type"]=="Primary Tumor"]
        if len(h["cases"])==1 and s and not any(x.get("is_ffpe") for x in s):
            for k in {x["submitter_id"][:16] for x in s}: d[k].append(dict(uuid=h["file_id"],bytes=h["file_size"],md5=h["md5sum"],workflow_version=h.get("analysis",{}).get("workflow_version")))
    return d
def listing(cache):
    out={}
    for p in PROJECTS:
        a,b=query(p,"Gene Expression Quantification","STAR - Counts"),query(p,"Gene Level Copy Number","ASCAT3"); seen=set(); rows=[]
        for k in sorted(set(a)&set(b)):
            if len(a[k])==len(b[k])==1 and k[:12] not in seen: seen.add(k[:12]); rows.append(dict(sample=k,rna=a[k][0],dna=b[k][0]))
        out[p]=rows; print(p,len(rows),"pairs",round(sum(r["rna"]["bytes"]+r["dna"]["bytes"] for r in rows)/1e9,2),"GB",flush=True)
    (cache/"list.json").write_text(json.dumps(out))
def bundle(specs):
    """One compressed GDC bundle. Every member is md5-checked. Missing or bad members are fetched singly."""
    got={}; want={s["uuid"]:s for s in specs}
    for n in range(8):
        left=[u for u in want if u not in got]
        if not left: return got
        try:
            if len(left)==1: r=requests.get("https://api.gdc.cancer.gov/data/"+left[0],timeout=(20,180)); files=[(left[0],r.content)] if r.ok else []
            else:
                r=requests.post("https://api.gdc.cancer.gov/data",json={"ids":left,"compress":True},timeout=(20,300)); files=[]
                if r.ok:
                    with tarfile.open(fileobj=io.BytesIO(r.content),mode="r:*") as t: files=[(m.name.split("/")[0],t.extractfile(m).read()) for m in t if m.isfile() and "/" in m.name]
            for u,c in files:
                if u in want and len(c)==want[u]["bytes"] and md5(c).hexdigest()==want[u]["md5"]: got[u]=c
        except (requests.RequestException,tarfile.TarError,EOFError,OSError): pass
        if len(got)<len(want): time.sleep(min(60,3*2**n))
    raise ValueError("failed "+str(left))
def one(row,genes,got):
    t=got[row["rna"]["uuid"]].decode(); assert t.startswith("# gene-model: GENCODE v36")
    f=pd.read_csv(io.StringIO(t),sep="\t",comment="#",usecols=["gene_id","unstranded","tpm_unstranded"]); f=f[f.gene_id.str.startswith("ENSG")]; f.index=f.gene_id.str.split(".").str[0]; f=f[~f.index.duplicated(keep=False)].reindex(genes)
    call=np.full((3,3),np.nan)
    for l in got[row["dna"]["uuid"]].decode().splitlines()[1:]:
        q=l.split("\t"); g=q[0].split(".")[0]
        if g in DNA:
            try: call[list(DNA).index(g)]=[float(v) for v in q[5:8]]
            except ValueError: pass
    return f.tpm_unstranded.to_numpy(np.float32),call,float(f.unstranded.sum())
def fetch(cache):
    genes=pd.read_csv(ROOT/"output/trackA_a23_release/genes.tsv",sep="\t",index_col=0).index
    if not (cache/"absolute.txt").exists():
        r=requests.get("https://api.gdc.cancer.gov/data/"+PURITY,timeout=180); r.raise_for_status(); (cache/"absolute.txt").write_bytes(r.content)
    for p,rows in json.loads((cache/"list.json").read_text()).items():
        if (cache/(p+".npz")).exists(): continue
        t0=time.time()
        part=cache/("part_"+p); part.mkdir(exist_ok=True)
        def chunk(i):
            f=part/f"{i}.npz"
            if not f.exists():
                got=bundle([q[k] for q in rows[i:i+8] for k in ("rna","dna")]); v=[one(q,genes,got) for q in rows[i:i+8]]
                w=part/f"{i}.tmp.npz"; np.savez(w,a=np.stack([x[0] for x in v]),b=np.stack([x[1] for x in v]),c=np.array([x[2] for x in v])); w.replace(f)
            z=np.load(f); return list(zip(z["a"],z["b"],z["c"]))
        with ThreadPoolExecutor(8) as pool: r=[x for c in pool.map(chunk,range(0,len(rows),8)) for x in c]
        tmp=cache/(p+".tmp.npz"); np.savez(tmp,tpm=np.stack([a for a,_,_ in r]),dna=np.stack([b for _,b,_ in r]),depth=np.array([c for *_,c in r]),sample=np.array([q["sample"] for q in rows]),version=np.array([str(q["rna"]["workflow_version"])[:9] for q in rows])); tmp.replace(cache/(p+".npz"))
        print(p,len(rows),"done",round(time.time()-t0),"s",flush=True)
if __name__=="__main__":
    c=Path(sys.argv[1]); c.mkdir(parents=True,exist_ok=True); dict(list=listing,fetch=fetch)[sys.argv[2]](c)
