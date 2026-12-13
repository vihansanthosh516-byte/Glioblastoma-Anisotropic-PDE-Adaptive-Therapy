"""Pre-opening discovery diagnostics. No confirmatory data inputs or selection changes."""
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

from trackA_a23_apply import SCHEME
from trackA_a23_decision import COMPARATORS
from trackA_a23_folds import context
from trackA_a23_metrics import assess
from trackA_a23_rna import ROOT,require,roster
import trackA_a23_confirm as sealed


def main(cache,rscript):
    ix,y,subsets,_,folder=context(cache)
    records=roster()
    with np.load(folder/"all_oof.npz") as z:
        scores={k:z[k] for k in z.files}
    policy=json.loads(SCHEME.read_text())
    report=assess(y,scores,subsets,[records[i] for i in ix],policy)
    for key in ("primary_pass","incremental_pass","full_pass"):
        report.pop(key)
    report["scope"]="Discovery OOF diagnostics only. Model and thresholds selected here. No valid independent p-values."
    report["primary_operating"].pop("exact_random_order_p",None)
    report["stratified_sensitivity"].pop("exact_p",None)
    for v in report["methods"].values():
        for t in ("guarded","original"):
            if v[t]:
                v[t].pop("exact_random_order_p",None)
    for v in report["split_vs_other"].values():
        v.pop("sign_p",None)
    fit=json.loads((ROOT/"output/trackA_a23_copy_folds.json").read_text())["folds"]
    log=(cache/"cnv-folds.log").read_text()
    report["warnings"]=dict(copykat_low_confidence_fits=sum(bool(f["warning"]) for f in fit),
        folds_with_mixture_limits=sum(f["iteration_limits"]>0 for f in fit),total_fits=len(fit),
        copykat_bin_content=sorted(set(str(f["genes_in_bin"]) for f in fit)),
        maximum_absolute_reference_sensitivity=max(f["median_reference_max_delta"] for f in fit),
        cnvkit_overshoot_messages=log.count("Smoothing overshot"),common_cases=len(y))
    # Guard tests in disposable storage, with no calls to a data endpoint.
    with tempfile.TemporaryDirectory() as tmp:
        marker=Path(tmp)/"marker.json"
        sealed.write_once(marker,{"opened":True})
        try:
            sealed.write_once(marker,{"opened":False})
        except FileExistsError:
            pass
        else:
            raise AssertionError("Overwrite accepted")
        original=sealed.OPENED
        sealed.OPENED=marker
        try:
            sealed.check(cache,rscript)
        except ValueError as err:
            require("already opened" in str(err),"Guard failed for other reason")
        else:
            raise AssertionError("Re-entry accepted")
        finally:
            sealed.OPENED=original
    report["repeat_guard_tested"]=True
    require(len(report["methods"])==15 and len(COMPARATORS)==9,"Benchmark incomplete")
    print(report["primary_operating"],report["warnings"])
    (ROOT/"output/trackA_a23_review.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2])
