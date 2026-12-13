"""A23-R single-use release runner. Must run in the pushed isolated worktree."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from hashlib import sha256
from importlib import metadata
import json
from pathlib import Path
import platform
import subprocess
import sys
import traceback

import numpy as np

from trackA_a23_apply import SCHEME,RELEASE,predict,read_rna,score_digest
from trackA_a23_labels import assay
from trackA_a23_manifest import MANIFEST
from trackA_a23_metrics import assess
from trackA_a23_rna import ROOT,LOCK,download,require,verified

RECORD=ROOT/"output/trackA_a23_confirmation"
LOCKFILE=RELEASE/"lock.json"
OPENED=RECORD/"opened.json"
RESULT=RECORD/"aggregate.json"
PROTOCOL=ROOT/"paper/trackA_a23_prereg_R_2026-12-12.md"
FILES=("genes.tsv","basefit.json","additional.json","elastic_fit.npz","cnv_ref.npz","full-copy.rds","policy.json")


def now():
    return datetime.now(timezone.utc).isoformat()


def rel(p):
    return p.relative_to(ROOT).as_posix()


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT,text=True).strip()


def write_once(path,value):
    text=json.dumps(value,indent=2,allow_nan=False)+"\n"
    with path.open("x",encoding="utf-8") as f:
        f.write(text)
    require(json.loads(path.read_text())==value,"Failed read-back")


def digest(path):
    data=path.read_bytes()
    if path.suffix.lower() in (".r",".py",".md",".tsv"):
        data=data.replace(b"\r\n",b"\n")
    return sha256(data).hexdigest()


def environment(cache,rscript):
    code=b""".libPaths(c(commandArgs(TRUE)[1],.libPaths()))
cat(R.version.string,"\\n")
for (p in c("matrixStats","dlm","jsonlite","parallelDist","mixtools","MCMCpack","glmnet")) cat(p,as.character(packageVersion(p)),"\\n")
"""
    r=subprocess.check_output([rscript,"--vanilla","-",cache],input=code,stderr=subprocess.PIPE).decode().strip()
    python={k:metadata.version(k) for k in ("numpy","scipy","pandas","scikit-learn","torch","torch-geometric","requests")}
    local={d.name:d.version for d in metadata.distributions(path=[str(cache/"cnv")])}
    return dict(python=platform.python_version(),libraries=python,cnv_runtime=local,r=r)


def lockdata(cache,rscript):
    sources=list((ROOT/"src").glob("trackA_a23_*.py"))+list((ROOT/"src").glob("trackA_a23_*.R"))
    sources+=[ROOT/"src"/name for name in ("trackA_cdkn2a_metadata.py","trackA_glutamate_metadata.py")]
    files=[MANIFEST,PROTOCOL,*sources,*[RELEASE/k for k in FILES]]
    for tag in ("fixture","selection","replay","rehearsal","baselines","discovery_qc","metrics_fixture"):
        files.append(ROOT/f"output/trackA_a23_{tag}.json")
    assets=["checkpoint.range","edge","tail","gene_names_in_segments.csv","model/model_architecture.py",
            "model/utils_model.py","mixtools/libs/x64/mixtools.dll","mixtools-src.tar.gz"]
    copy="copykat-01924c0999bb660064da8d3e1561615ac6efb76f/"
    assets.extend(copy+k for k in ("R/baseline.norm.cl.R","R/baseline.GMM.R","R/CNA.MCMC.R","data/sysdata.rda"))
    # Pin runtime sources too. No bytecode caches, shell state, credentials or clinical contents.
    for lib in ("cnvlib","skgenome"):
        assets.extend(p.relative_to(cache).as_posix() for p in (cache/"cnv"/lib).rglob("*.py"))
    require(digest(MANIFEST)==LOCK,"Changed assay manifest")
    policy=json.loads(SCHEME.read_text())
    discovery=json.loads((ROOT/"output/trackA_a23_selection.json").read_text())
    require(policy["winner"] in discovery["eligible"] and policy["winner"]==discovery["winner"]
            and policy["cuts"]==discovery["cuts"],"Bad policy")
    require(json.loads((ROOT/"output/trackA_a23_rehearsal.json").read_text())["singleton_primary_check"],
            "No verification")
    return dict(protocol="732303b",selection="1d1e8eb",assay_manifest_sha256=LOCK,
         policy=policy["winner"],threshold=policy["primary_cut"],
         rule="One primary policy. Utility and incremental superiority separate. No retuning.",
         commands=["src/trackA_a23_confirm.py CACHE RSCRIPT "+s for s in ["verify","fetch","once"]],
         runtime=environment(cache,rscript),
         sha256={rel(p):digest(p) for p in sorted(files)},
         cache_sha256={a:digest(cache/a) for a in sorted(assets)})


def check(cache,rscript):
    require(not OPENED.exists() and not RESULT.exists(),"Confirmation already opened")
    locked=json.loads(LOCKFILE.read_text())
    live=lockdata(cache,rscript)
    for k,v in locked.items():
        require(v==live[k],"Locked component changed: "+k)
    require(live==locked,"Unexpected lock drift")
    commit=git("log","-1","--format=%H","--",rel(LOCKFILE))
    require(len(commit)==40,"Uncommitted release")
    git("fetch","origin","main")
    git("merge-base","--is-ancestor",commit,"origin/main")
    require(not git("ls-tree","-r","--name-only","origin/main","--",rel(RECORD)),"Already opened remotely")
    require(not git("diff","--name-only",commit,"--",rel(LOCKFILE),*locked["sha256"]),"Unreleased change")
    require(not git("status","--porcelain"),"Use the clean isolated checkout")
    return commit


def get_files(cache,fetch):
    # Before opening, inspect only byte counts and checksums in both assays.
    rows=json.loads(MANIFEST.read_text())["cohorts"]["confirmatory"]["files"]
    folder=cache/"sealed-a23r"
    folder.mkdir(exist_ok=True)
    def one(spec):
        path=folder/spec["uuid"]
        if fetch:
            download(path,spec)
        require(verified(path,spec),"Missing or corrupt sealed assay")
    todo=[row[k] for row in rows for k in ("rna","dna")]
    with ThreadPoolExecutor(4) as pool:
        for i,_ in enumerate(pool.map(one,todo),1):
            if i%25==0:
                print(i,"verified payloads",flush=True)
    return rows,folder



def publish_marker(commit):
    RECORD.mkdir(exist_ok=True)
    write_once(OPENED,dict(started_utc=now(),release=commit,lock_sha=digest(LOCKFILE),
                          scope="A23-R once only. Count this cohort spent from this marker."))
    print(git("status","--short"),flush=True)
    git("add","--",rel(OPENED))
    git("commit","-m","Track A: mark the sole confirmatory run before any assay decoding","--",rel(OPENED))
    git("pull","--rebase","origin","main")
    git("push","origin","HEAD:main")
    require(git("rev-parse","HEAD")==git("rev-parse","origin/main"),"Unverified start marker")
    git("merge-base","--is-ancestor",commit,"HEAD")
    locked=json.loads(LOCKFILE.read_text())
    require(not git("diff","--name-only",commit,"--",rel(LOCKFILE),*locked["sha256"]),"Post-marker drift")


def once(cache,rscript,commit,rows,folder):
    publish_marker(commit)
    try:
        policy=json.loads(SCHEME.read_text())
        print("Reading confirmatory RNA",flush=True)
        genes,tpm,counts,rna_ix,reasons=read_rna(folder,rows)
        scores,details=predict(cache,rscript,genes,tpm,counts,cache/"a23-once")
        # Commit to every specimen probability before parsing even one DNA label.
        with (cache/"a23-once"/"probabilities.npz").open("xb") as f:
            np.savez(f,**scores,rna_ix=rna_ix)
        write_once(RECORD/"predicted.json",dict(predicted_utc=now(),prediction_digest=score_digest(scores),
                     rna_exclusions=reasons,details=details))
        print("Predictions fixed. Reading confirmatory DNA once.",flush=True)
        good=np.zeros(len(rows),dtype=bool)
        good[rna_ix]=True
        ix,y,groups,dispositions=assay([folder/r["dna"]["uuid"] for r in rows],good)
        positions=np.searchsorted(rna_ix,ix)
        require(np.array_equal(rna_ix[positions],ix),"Case ordering drift")
        with (cache/"a23-once"/"labels.npz").open("xb") as f:
            np.savez(f,ix=ix,y=y,**groups)
        data=dict(release=commit,finished_utc=now(),dispositions=dispositions,
                  scores_sha256=score_digest(scores),prespecified_policy=policy["winner"])
        if len(y)<50 or min(np.bincount(y,minlength=2))<15:
            data.update(primary_pass=False,full_pass=False,stop="Insufficient eligible cases or classes")
        else:
            paired={k:p[positions] for k,p in scores.items()}
            data.update(assess(y,paired,groups,[rows[i] for i in ix],policy))
            referred=scores[policy["winner"]]>=policy["primary_cut"]
            extra=np.setdiff1d(np.arange(len(rna_ix)),positions)
            data["all_rna_workload"]=dict(usable=len(rna_ix),referred=int(referred.sum()),
                deferred=int((~referred).sum()),outside_endpoint=len(extra),
                outside_endpoint_referred=int(referred[extra].sum()),unscorable=len(rows)-len(rna_ix),
                scope="Includes RNA-usable cases with ambiguous DNA. No truth imputed.")
        write_once(RESULT,data)
        print(data["dispositions"],data.get("primary_operating"),data["primary_pass"],flush=True)
    except BaseException as exc:
        write_once(RECORD/"failure.json",dict(time_utc=now(),release=commit,error=type(exc).__name__,
                   locations=[Path(t.filename).name+"#"+str(t.lineno) for t in traceback.extract_tb(sys.exc_info()[2])]))
        raise


def main(cache,rscript,operation):
    if operation=="lock":
        require(not OPENED.exists(),"Prior use recorded")
        write_once(LOCKFILE,lockdata(cache,rscript))
        print("Lock digest",digest(LOCKFILE))
        return
    commit=check(cache,rscript)
    print("Verified release",commit,flush=True)
    if operation=="verify":
        return
    require(operation in ("fetch","once"),"Use verify, fetch or once")
    rows,folder=get_files(cache,operation=="fetch")
    if operation=="once":
        require(not (cache/"a23-once"/"probabilities.npz").exists(),"Cached predictions already exist")
        once(cache,rscript,commit,rows,folder)


if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2],sys.argv[3])
