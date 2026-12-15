"""Read cohort metadata for ascertainment methods only. Excludes all molecular result fields."""
from collections import Counter
from pathlib import Path
from hashlib import sha256
import json
from trackA_finish_inventory import filt, GDC, get, AUDIT
from trackA_finish_hcmi import digest

OUT=Path(__file__).resolve().parents[1]/"output"
PARENT=OUT/"trackA_finish_hcmi.json"


def run():
    inventory=json.loads(PARENT.read_text("utf8"))
    fields=["submitter_id","follow_ups.molecular_tests.gene_symbol",
            "follow_ups.molecular_tests.molecular_analysis_method"]
    query=dict(filters=filt({"project.project_id":["HCMI-CMDC"],"primary_site":["Brain"]}),
               fields=",".join(fields),size=1000)
    assert "test_result" not in query["fields"]
    response=get(GDC+"cases",query,True)
    assert not response.get("warnings")
    md={}
    for c in response["data"]["hits"]:
        key=digest(c["submitter_id"])
        assert key not in md
        tests=[t for f in c.get("follow_ups",[]) for t in f.get("molecular_tests",[])]
        assert all("test_result" not in t for t in tests)
        md[key]=[(t["gene_symbol"],t.get("molecular_analysis_method","not recorded"))
                 for t in tests if t.get("gene_symbol") in ("IDH1","IDH2")]
    pairs=inventory["files"]
    assert len(pairs)==len(set(row["case_sha256"] for row in pairs))
    result={}
    for status in ["all matched","adult untreated solid"]:
        names=[row["case_sha256"] for row in pairs if status=="all matched" or row["screen"]==status]
        assert len(names)==(inventory["unique_paired_patients"] if status=="all matched" else inventory["eligibility"][status])
        by_case=[md[key] for key in names]
        result[status]=dict(patients=len(names),genes={gene:dict(
          patients_with_gene_named=sum(any(g==gene for g,_ in tests) for tests in by_case),
          records_per_method=Counter(method for tests in by_case for g,method in tests if g==gene),
          patients_per_method=Counter(method for tests in by_case for method in {m for g,m in tests if g==gene}))
          for gene in ("IDH1","IDH2")})
    return dict(queries=AUDIT,manifest_sha256=inventory["manifest_sha256"],
        source_sha256=sha256(PARENT.read_bytes()).hexdigest(),counts=result,
        interpretation="Gene and method names can overlap within a patient. Test results, variant data, expression and DNA copy states were never requested. No genotype or eligible roster is inferred. These fields are insufficient for IDH ascertainment.",
        status="metadata only")


if __name__=="__main__":
    path=OUT/"trackA_finish_hcmi_methods.json"
    data=run()
    path.write_text(json.dumps(data,indent=2)+"\n","utf8")
    read=json.loads(path.read_text("utf8"))
    assert data==read
    print(read["counts"])
