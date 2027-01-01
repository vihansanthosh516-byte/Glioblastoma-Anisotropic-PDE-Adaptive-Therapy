"""Track A A23-P: independent arithmetic readback of output/trackA_pancan_test/aggregate.json.

Recomputes, from counts only: pooled totals from per-site rows, exact one-sided 95% Clopper-Pearson lower bound,
sent fraction, the minimum number of losses found that meets both recall marks, and the DNA disposition totals.
Writes output/trackA_pancan_test_readback.json. Reads no patient-level value.
"""
import json
from pathlib import Path
from scipy.stats import beta

ROOT = Path(__file__).resolve().parents[1]
A = json.loads((ROOT / "output/trackA_pancan_test/aggregate.json").read_text())


def lower(k, n):
    return 0.0 if k == 0 else float(beta.ppf(0.05, k, n - k + 1))


def main():
    s = A["sites"]
    tot = {k: sum(v[k] for v in s.values()) for k in ("n", "losses", "found", "sent")}
    p = A["primary_operating"]
    chk = {
        "site_sums_match": tot == {k: p[k] for k in ("n", "losses", "found", "sent")},
        "site_sums": tot,
        "recall": p["found"] / p["losses"],
        "lower95_recomputed": lower(p["found"], p["losses"]),
        "lower95_reported": p["recall_lower95"],
        "sent_fraction": p["sent"] / p["n"],
        "min_found_to_pass": min(k for k in range(p["losses"] + 1)
                                 if k / p["losses"] >= 0.85 and lower(k, p["losses"]) >= 0.80),
        "lower95_at_108": lower(108, p["losses"]),
        "evaluable_equals_losses_plus_kept": A["evaluable"] == A["losses"] + A["kept"],
        "zero_by_site_equals_losses": sum(v.get("zero", 0) for v in A["dna_by_site"].values()) == A["losses"],
        "mixed_excluded": sum(v.get("mixed", 0) for v in A["dna_by_site"].values()),
        "listed_minus_evaluable": A["listed"] - A["evaluable"],
        "gates_all_true": all(A["gates"].values()),
    }
    chk["lower95_matches"] = abs(chk["lower95_recomputed"] - chk["lower95_reported"]) < 1e-9
    out = ROOT / "output/trackA_pancan_test_readback.json"
    out.write_text(json.dumps(chk, indent=1) + "\n")
    print(json.dumps(chk, indent=1))


if __name__ == "__main__":
    main()
