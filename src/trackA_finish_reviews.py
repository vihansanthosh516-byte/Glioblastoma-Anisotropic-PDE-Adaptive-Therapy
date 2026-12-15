"""Read independent review files, check completeness, and summarize the scoring gate only."""
from pathlib import Path
from hashlib import sha256
import argparse
import json
import math

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
CATEGORIES = ("clinical_relevance","novelty","data_feasibility","statistical_validity",
              "bias_honesty","presentability")
AGENTS = {
    1: ["v1_clinical_fresh","v1_novelty","v1_feasibility","v1_statistics_fresh",
        "v1_bias_fresh","v1_presentability_fresh","v1_red_team_fresh"],
    2: ["v2_clinical","v2_novelty","v2_feasibility","v2_statistics",
        "v2_bias","v2_presentability","v2_red_team"],
}


def digest(path):
    # Git checkouts may use CRLF.
    return sha256(path.read_bytes().replace(b"\r\n",b"\n")).hexdigest()


def required(data, *names):
    for name in names:
        if data.get(name):
            return data[name]
    raise ValueError(f'Missing or empty {names}')


def summarize(version):
    plans = list((ROOT / "paper").glob(f"trackA_finish_plan_v{version}_*.md"))
    if len(plans) != 1:
        raise ValueError(f"Expected one plan, found {plans}")
    plan = plans[0]
    reports = []
    agents = AGENTS[version]
    assert len(agents) == len(set(agents)) == 7
    for category,agent in zip(CATEGORIES+("red_team",),agents):
        path = OUT / f"trackA_review_v{version}_{category}.json"
        data = json.loads(path.read_text("utf-8-sig"))
        assert Path(required(data,"plan_filename","plan")).name == plan.name
        assert required(data,"category") and required(data,"evidence","reviewed_evidence")
        problems=required(data,"problems","concrete_problems")
        assert isinstance(problems,list)
        entry=dict(category=category,agent=agent,source=str(path.relative_to(ROOT).as_posix()),
                   sha256_lf=digest(path),issues=len(problems))
        if category=="red_team":
            assert len(problems)==10
            assert [r["rank"] for r in problems]==list(range(1,11))
            assert all(r["problem"] and r["fix"] for r in problems)
        else:
            score=required(data,"score") if data.get("score")!=0 else 0
            assert type(score) in (int,float) and math.isfinite(score) and 0<=score<=10
            fixes=required(data,"fixes","actionable_fixes","concrete_fixes")
            assert isinstance(fixes,list)
            entry.update(score=score,meets_threshold=score>=8,fixes=len(fixes))
            required(data,"reason","rationale")
        if category in ("novelty","red_team"):
            searches=required(data,"searches","search_log","web_searches")
            assert all(x.get("query") and type(x.get("returned_count",x.get("hit_count"))) is int
                       and x.get("returned_count",x.get("hit_count"))>=0 for x in searches)
            # Returned counts include irrelevant hits. A search may yield no cited source.
            assert data.get("external_urls") or all(isinstance(x.get("urls"),list) for x in searches)
            assert data.get("external_urls") or any(x["urls"] for x in searches)
            entry["logged_individual_searches"]=len(searches)
            if version>=2:
                entry["queries_without_cited_results"]=sum(not x.get("urls") for x in searches)
        reports.append(entry)
    return dict(plan=plan.relative_to(ROOT).as_posix(),plan_sha256_lf=digest(plan),
        stage="plan",reviewer_launch=dict(model_requested="gpt-6-luna",fork_turns="none",
        basis="Recorded launch arguments. The free-text self-description in each original review is preserved."),
        rule="Each scored category at least 8/10. Score alone cannot authorize locking or opening data.",
        reviews=reports,n_passing=sum(r.get("meets_threshold",False) for r in reports),
        min_score=min(r["score"] for r in reports if "score" in r),
        score_gate_passed=all(r["meets_threshold"] for r in reports if "score" in r))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("version",type=int)
    v=parser.parse_args().version
    result=summarize(v)
    path=OUT/f"trackA_finish_gate_v{v}.json"
    path.write_text(json.dumps(result,indent=2)+"\n","utf8")
    assert json.loads(path.read_text("utf8"))==result
    print([(r['category'],r.get('score'),r['issues']) for r in result['reviews']])
    print("score_gate_passed",result["score_gate_passed"])
