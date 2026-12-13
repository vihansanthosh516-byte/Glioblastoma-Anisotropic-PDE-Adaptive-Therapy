"""Freeze all fitted objects from the selected run and practice the complete scoring path."""
from hashlib import sha256
from pathlib import Path
import json
import shutil
import sys

import numpy as np
import pandas as pd

from trackA_a23_apply import RELEASE,SCHEME,read_rna,predict,panel,score_digest
from trackA_a23_folds import context
from trackA_a23_rna import ROOT,roster,require
from trackA_a23_cache import load
from trackA_a23_models import probability


def main(cache,rscript):
    require(not (RELEASE/"lock.json").exists(),"Cannot replace a released fit")
    ix,y,_,_,folder=context(cache)
    source=json.loads((ROOT/"output/trackA_a23_selection.json").read_text())
    require(source["winner"] is not None and source["n"]==len(y),"Discovery did not pass")
    require(sha256((folder/"all_oof.npz").read_bytes()).hexdigest()==source["all_oof_digest"],"OOF drift")
    RELEASE.mkdir(exist_ok=True)
    for name in ["basefit.json","additional.json","elastic_fit.npz","cnv_ref.npz","full-copy.rds"]:
        shutil.copyfile(folder/name,RELEASE/name)
    genes,_,x,c=load(cache)
    genes.to_csv(RELEASE/"genes.tsv",sep="\t",lineterminator="\n")
    chosen=source["winner"]
    config=dict(protocol="732303b",selection="1d1e8eb",winner=chosen,cuts=source["cuts"],
        primary_cut=source["cuts"][chosen]["guarded"],original_superiority_development_pass=source[
            "original_superiority_development_pass"],direction="refer if score >= threshold",
        intended_use="Prioritize archival specimens for DNA testing in this benchmark only.")
    SCHEME.write_text(json.dumps(config,indent=2,allow_nan=False)+"\n")
    print("Fitted models copied",flush=True)
    rows=roster()
    g,tpm,raw,indices,exclusions=read_rna(cache/"star",rows)
    require(np.array_equal(indices,np.arange(len(x))) and g.equals(genes) and np.array_equal(x,tpm) and
            np.array_equal(c,raw) and not exclusions,"End-to-end input mismatch")
    scores,details=predict(cache,rscript,g,tpm,raw,cache/"discovery-rehearsal")
    np.savez(cache/"discovery-rehearsal"/"predictions.npz",**scores)
    require(details["methods"]==15,"Missing models")
    # Compare the exported full fits with actual discovery projections from fitting.
    base=json.loads((RELEASE/"basefit.json").read_text())
    ref={"rcane":np.load(cache/"rcane-discovery.npy")[ix],
         "copykat":np.array(json.loads((folder/"full-copy.meta.json").read_text())["scores"]),
         "cnvkit":np.array(json.loads((folder/"full-cnv.json").read_text())["scores"])}
    deltas={}
    for k,vals in ref.items():
        deltas[k]=float(np.max(np.abs(scores[k][ix]-probability(base[k],vals[:,None]))))
        require(deltas[k]<1e-5,"Regional projection drift "+k)
    single=panel(g,np.log2(1+x[:1]))[chosen][0]
    require(np.isclose(single,scores[chosen][0],atol=1e-10,rtol=0),"Primary policy batch drift")
    mixed=np.setdiff1d(np.arange(len(rows)),ix)
    extra=int((scores[chosen][mixed]>=config["primary_cut"]).sum())
    oof_referrals=source["methods"][chosen]["guarded"]["referrals"]
    details.update(scope="Discovery-only deployment rehearsal. No in-sample accuracy reported.",
        release_digest_of_practice_predictions=score_digest(scores),
        max_fitted_probability_differences=deltas,singleton_primary_check=True,
        mixed_n=len(mixed),mixed_referred_full_fit=extra,
        all_matched_workload_oof_plus_excluded=oof_referrals+extra,
        label="Workload combines eligible OOF referrals and never-trained-on mixed RNA. No mixed outcome inference.")
    print(details)
    (ROOT/"output/trackA_a23_rehearsal.json").write_text(json.dumps(details,indent=2)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2])
