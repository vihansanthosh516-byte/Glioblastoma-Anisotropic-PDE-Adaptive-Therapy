"""A23-R supplemental arithmetic. Input consists entirely of aggregate public results.
Conditional performance and total first-pass workload have different denominators.
"""
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, isclose
from pathlib import Path

from scipy.stats import binomtest


OUT = Path(__file__).resolve().parents[1] / "output"


def check(value, message):
    if not value:
        raise ValueError(message)


def interval(k, n):
    b = binomtest(k, n).proportion_ci(confidence_level=.95, method="exact")
    return [float(b.low), float(b.high)]


def allocation(n, positives, budget):
    """Number of equally likely subsets at each possible count of positives."""
    counts = [comb(positives, k) * comb(n - positives, budget - k) if k <= budget else 0
              for k in range(positives + 1)]
    check(sum(counts) == comb(n, budget), "Invalid random allocation count")
    return counts


def stratified_check(data):
    counts = [1]
    for s in data["stratified_sensitivity"]["strata"]:
        b = allocation(s["n"], s["events"], s["referrals"])
        joint = [0] * (len(counts) + len(b) - 1)
        for i, a in enumerate(counts):
            for j, m in enumerate(b):
                joint[i+j] += a*m
        counts = joint
    p = float(Fraction(sum(counts[data["primary_operating"]["true_positive"]:]), sum(counts)))
    check(isclose(p, data["stratified_sensitivity"]["exact_p"], rel_tol=1e-10),
          "Stratified enrichment failure")
    return p


def audit(data, readback):
    main = data["primary_operating"]
    all_rna = data["all_rna_workload"]
    n, pos = main["n"], main["events"]
    tp, fp = main["true_positive"], main["false_positive"]
    fn, tn = main["missed"], main["true_negative"]
    budget = tp + fp
    outside = all_rna["outside_endpoint"]
    extra = all_rna["outside_endpoint_referred"]
    unknown_deferred = outside - extra
    check(tp+fn == pos and tp+fp+tn+fn == n, "Invalid confusion table")
    check(n+outside == all_rna["usable"] and outside == data["dispositions"]["dna_dispositions"]["mixed"],
          "Excluded cases must be exactly the mixed calls for this table")
    check(budget+extra == all_rna["referred"] and tn+fn+unknown_deferred == all_rna["deferred"],
          "Referral totals disagree")
    check(data["primary_pass"] == readback["pass_reproduced"] and readback["digest_verified"] and
          readback["primary"] == data["primary"] and readback["release"] == data["release"], "Wrong readback")
    checks = 0
    for name, r in data["split_vs_other"].items():
        sign = sum(comb(n, k) for k in range(r["margin_wins"], n+1)) / 2**n
        check(isclose(sign, r["sign_p"], rel_tol=1e-10), "Bad sign tail")
        check(isclose(data["methods"][name]["brier"] - data["methods"]["split"]["brier"],
                      r["mean_brier_gain"], abs_tol=1e-12), "Bad contrast")
        checks += 1
    paired = {}
    for key, z in readback["descriptive_guarded_overlap"].items():
        m = data["methods"][key]["guarded"]
        dhit = z["primary_only_hits"] - z["other_only_hits"]
        dfalse = z["primary_only_false"] - z["other_only_false"]
        check(z["both_hits"] + z["primary_only_hits"] == tp and
              z["both_hits"] + z["other_only_hits"] == m["true_positive"] and
              z["other_only_hits"] + z["neither_hits"] == fn and
              dhit+dfalse == budget-m["referrals"], "Unpaired referral counts")
        paired[key] = {"change_in_hits": dhit, "change_in_negative_referrals": dfalse,
                       "change_in_referrals": dhit + dfalse, "shared_hits": z["both_hits"]}
    null = allocation(n, pos, budget)
    avg = sum(k*c for k, c in enumerate(null)) / sum(null)
    check(isclose(avg, main["expected_random_hits"]), "Uniform referral expectation")
    return dict(
        scope="Post-test arithmetic on previously reported counts only. All thresholds unchanged.",
        release=data["release"], endpoint_evaluable=n, all_usable=all_rna["usable"],
        priority={"zero": tp, "negative": fp, "mixed": extra, "total": budget+extra},
        deferred={"zero": fn, "negative": tn, "mixed": unknown_deferred, "total": fn+tn+unknown_deferred},
        all_rna_referral_fraction=all_rna["referred"]/all_rna["usable"],
        all_rna_referral_ci95=interval(all_rna["referred"], all_rna["usable"]),
        evaluable_deferred_zero_fraction=fn/(tn+fn), evaluable_deferred_zero_ci95=interval(fn, tn+fn),
        expected_extra_hits_vs_equal_random=tp-avg,
        exact_workflow_stratified_p_verified=stratified_check(data),
        split_gain_and_sign_checks=checks, guarded_primary_minus_other=paired,
        uncertainty="Exact two-sided 95% binomial intervals. Differences in counts are descriptive.",
        interpretation="DNA separates mixed rows only after testing. Never call mixed rows negative. "
                       "Deferral describes order, not actual cost saved or permission to omit DNA.")

def build():
    files = [OUT / "trackA_a23_confirmation/aggregate.json", OUT / "trackA_a23_readback.json"]
    data = audit(*(json.loads(p.read_text()) for p in files))
    data["source_sha256"] = {p.relative_to(OUT).as_posix(): sha256(p.read_bytes()).hexdigest() for p in files}
    return data


if __name__ == "__main__":
    check(allocation(6, 3, 3) == [1, 9, 9, 1], "Equal budget fixture")
    check(allocation(4, 3, 4) == [0, 0, 0, 1], "Full budget fixture")
    check(allocation(4, 3, 0) == [1, 0, 0, 0], "Empty budget fixture")
    info = build()
    print(info["priority"], info["deferred"])
    (OUT / "trackA_a23_workload.json").write_text(json.dumps(info, indent=2) + "\n")
