"""Outcome-free G-SAM preparation. No path for reading patient data."""
from pathlib import Path
import json
import tempfile
from math import ceil, isfinite
import numpy as np
from scipy.stats import beta, binom

from trackA_cdkn2a_score import assets, score

OUT = Path(__file__).resolve().parents[1] / "output"


def classify_fixture(span, segments):
    """Simulated BED coordinates only. Assume source independently validated integer calls."""
    lo, hi = span
    cursor, states = lo, set()
    for a,b,cn,passed in sorted(segments, key=lambda x: x[:2]):
        if a >= b:
            return "invalid"
        if b <= lo or a >= hi:
            continue
        if not passed or type(cn) is not int or cn < 0:
            return "unresolved"
        if max(lo,a) != cursor:
            return "gap_or_overlap"
        cursor = min(b,hi)
        states.add(cn)
    if cursor != hi:
        return "incomplete"
    return "zero" if states == {0} else "mixed" if 0 in states else "retained"


def dna_tests():
    z = (0,15,0,True)
    right = (15,30,0,True)
    tests = {
        "two_adjacent_zero": ([right,z],"zero"),
        "boundary_touch": ([(0,10,1,True),(10,20,0,True),(20,22,2,True)],"zero"),
        "one_base_retained": ([(10,19,0,True),(19,20,1,True)],"mixed"),
        "one_base_gap": ([z,(16,20,0,True)],"gap_or_overlap"),
        "duplicate": ([z,z,right],"gap_or_overlap"),
        "intersecting_segments": ([z,(14,25,1,True)],"gap_or_overlap"),
        "partial": ([z],"incomplete"),
        "empty": ([],"incomplete"),
        "retained": ([(9,15,1,True),(15,20,3,True)],"retained"),
        "low_confidence": ([(0,30,0,False)],"unresolved"),
        "relative_ratio": ([(0,30,-0.415,True)],"unresolved"),
        "unknown": ([(0,30,None,True)],"unresolved"),
        "invalid_interval": ([(12,12,0,True)],"invalid"),
    }
    results = {k:classify_fixture((10,20),rows) for k,(rows,_) in tests.items()}
    if results != {k:v for k,(_,v) in tests.items()}:
        raise ValueError("Fixture classification mismatch")
    return results


def rna_tests():
    genes, fit, policy = assets()
    g = genes.copy()
    g["unstranded"] = 1
    g["tpm_unstranded"] = 1e6/len(g)
    errors = {}
    with tempfile.TemporaryDirectory() as d:
        p = Path(d)/"synthetic.tsv"
        def write(frame,version="v36"):
            with p.open("w",encoding="utf8",newline="") as f:
                f.write("# gene-model: GENCODE "+version+"\n")
                frame.to_csv(f,sep="\t")
        write(g)
        good = score(p)
        if not isfinite(good["raw_score"]) or good["threshold"] != policy["primary_cut"]:
            raise ValueError("Frozen reference failed")
        for kind in ("featureCounts","old_annotation","invalid_TPM","fractional_counts","wrong_symbol"):
            f = g.copy()
            if kind == "featureCounts":
                f = f[["unstranded"]].rename(columns={"unstranded":"sample"})
                f.index.name = "Geneid"
            elif kind == "invalid_TPM":
                f["tpm_unstranded"] = 0.
            elif kind == "fractional_counts":
                f["unstranded"] = 1.5
            elif kind == "wrong_symbol":
                f.loc[fit["reference"]["ids"][0],"gene_name"] = "OTHER"
            write(f, "v31lift37" if kind in ("old_annotation","featureCounts") else "v36")
            try:
                score(p)
            except ValueError as e:
                expected = {"featureCounts":"Usecols", "old_annotation":"GENCODE", "invalid_TPM":"TPM",
                            "fractional_counts":"counts", "wrong_symbol":"identity"}
                if expected[kind] not in str(e):
                    raise
                errors[kind] = "rejected"
            else:
                raise ValueError("Bad input accepted")
    return dict(valid_input="accepted",bad_inputs=errors,required_unique_rows=len(g),
                model_genes=9+len(fit["reference"]["left"])+len(fit["reference"]["right"]))


def scenario(n, prevalence, sensitivity, specificity):
    # Enumerate positives, true positives and false positives under an illustrative iid model.
    # Use historical A23-R conditions for comparison only, never a new success rule.
    from scipy.stats import hypergeom
    p_size = p_pass = 0.
    for events in range(15,n-15+1):
        mass = binom.pmf(events,n,prevalence)
        p_size += mass
        hits = np.arange(ceil(.85*events),events+1)
        hits = hits[beta.ppf(.05,hits,events-hits+1)>=.70]
        fp = np.arange(n-events+1)
        tests = hits[:,None]+fp
        ok = ((tests/n<=.80) & (hits[:,None]/events-tests/n>=.15-1e-12) &
              (hypergeom.sf(hits[:,None]-1,n,events,tests)<=.05))
        p_pass += mass*(binom.pmf(hits,events,sensitivity) @ ok @ binom.pmf(fp,n-events,1-specificity))
    if not 0 <= p_pass <= p_size+1e-10 <= 1.000001:
        raise ValueError("Impossible design probability")
    return dict(n=n,assumed_prevalence=prevalence,assumed_sensitivity=sensitivity,
                assumed_specificity=specificity,class_minimum_probability=float(p_size),
                historical_utility_probability=float(p_pass))


if __name__ == "__main__":
    upper=json.loads((OUT/"trackA_gsam_schema_2026-12-18.json").read_text())["candidate_resections"]["R1"]
    scenarios=[scenario(n,pr,se,sp) for n in (50,80,upper["single_file_single_run"],upper["with_RNA_alias"])
               for pr in (.25,.5,.65) for se,sp in ((.85,.65),(.90,.75),(.95,.75))]
    report=dict(scope="Artificial fixtures and hypothetical independent patient scenarios only",
                dna=dna_tests(),rna=rna_tests(),scenarios=scenarios,
                limits="Historical triage criteria only. No superiority, calibration or coverage guarantee. No clinical data.")
    path=OUT/"trackA_gsam_preflight_2026-12-19.json"
    path.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    r=json.loads(path.read_text())
    print(len(r["dna"]),r["rna"],len(r["scenarios"]))
    print([(x["n"],round(x["historical_utility_probability"],4)) for x in r["scenarios"]
           if x["assumed_prevalence"]==.5 and x["assumed_sensitivity"]==.90])
