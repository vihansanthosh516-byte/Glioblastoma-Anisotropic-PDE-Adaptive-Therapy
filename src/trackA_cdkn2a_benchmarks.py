"""Generate the A23-R paired comparison supplement and CSV without specimen data."""
import csv
import json

from trackA_cdkn2a_workload import OUT, build, check

NAMES = {
    "prevalence": "Prevalence",
    "single": "CDKN2A only",
    "trio": "Three genes",
    "cnvkit": "CNVkit",
    "unrestricted": "Same inputs, unrestricted",
    "genome": "Genome-wide elastic net",
    "rcane": "RCANE",
    "cnape": "CNAPE",
    "copykat": "CopyKAT",
    "constrained": "Frozen primary rule",
    "split": "Split locus",
    "no_context": "Split without tissue context",
    "no_flank": "Split without flanks",
    "nonlocal": "Split with nonlocal controls",
    "locus_only": "Split locus only",
}
SUPPLEMENT = OUT / "trackA_a23_benchmarks.md"
CSV = OUT / "trackA_a23_benchmarks.csv"


def read(name):
    return json.loads((OUT / ("trackA_a23_" + name + ".json")).read_text())


def flatten(target, values, prefix=""):
    for key, value in values.items():
        name = prefix + key
        if isinstance(value, list):
            check(len(value) == 2, "Expected interval pair")
            target[name + "_lo"], target[name + "_hi"] = value
        else:
            target[name] = value


def rows():
    dev, test = read("review"), read("confirmation/aggregate")
    meta, policy = read("selection"), read("release/policy")
    check(build() == read("workload"), "Stale workload audit")
    check(policy["cuts"] == meta["cuts"] and
          policy["winner"] == meta["winner"] == test["primary"] == dev["primary"], "Lock mismatch")
    check(set(NAMES) == set(dev["methods"]) == set(test["methods"]), "Incomplete methods")
    for cohort, report in (("discovery_oof", dev), ("confirmation", test)):
        for name, text in NAMES.items():
            r = report["methods"][name]
            gains = report["split_vs_other"].get(name, {})
            for kind in ("original", "guarded"):
                d = r[kind]
                check(d["threshold"] == policy["cuts"][name][kind] and d["events"] == report["events"]
                      and d["n"] == report["n"], "Inconsistent cohorts or operating cutoffs")
                out = dict(cohort=cohort, method=name, method_label=text,
                           policy=kind, selected_policy=(name == test["primary"] and kind == "guarded"),
                           brier=r["brier"], roc_auc=r["roc_auc"], ap=r["pr_auc_average_precision"],
                           mean_score=r["mean_probability"], event_rate=r["observed"],
                           mean_score_minus_event_rate=r["calibration_gap"],
                           calibration_abs_gap_weighted=r["calibration"]["absolute_gap_weighted"],
                           gain_selected_over_method=r["selected_brier_gain"],
                           gain_split_over_method=gains.get("mean_brier_gain"),
                           split_wins_above_margin=gains.get("margin_wins"),
                           split_oracle_max_wins=gains.get("oracle_win_ceiling"),
                           split_sign_p=gains.get("sign_p"))
                flatten(out, r["bootstrap95"], "bootstrap95_")
                # Keep explicit denominators for cutoffs that refer nobody.
                details = d.copy()
                details.setdefault("exact_random_order_p", None)
                details["deferred"] = details.pop("avoided")
                if details["precision_ci95"] is None:
                    details["precision_ci95"] = [None, None]
                flatten(out, details)
                yield out


def interval(pair):
    return f"{pair[0]:.3f} to {pair[1]:.3f}"


def supplement():
    dev, test = read("review"), read("confirmation/aggregate")
    title = """# A23-R · All frozen comparisons

The [preregistered test](../paper/trackA_a23_prereg_R_2026-12-12.md) assigned the primary decision to the discovery-selected constrained rule at its buffered cutoff. Every other row is descriptive. No new model was selected here.

The [full CSV](trackA_a23_benchmarks.csv) has one row per method, cohort and cutoff. It includes all operating counts, exact intervals, the original and buffered thresholds and paired probability comparisons. A blank precision means no referrals. Discovery p-values are omitted. A self-comparison has no sign test. The column selected_policy identifies the fixed pipeline in each cohort.

## Probability estimates

Sources are [out-of-fold discovery](trackA_a23_review.json) and [confirmation](trackA_a23_confirmation/aggregate.json). Brier is the mean squared error of the predicted probabilities. Lower is better. AUC is ROC area. AP is average precision. Gap is mean predicted probability minus the observed fraction, in percentage points. A positive gap means overprediction. Only the first Brier column uses discovery.

| Method | Discovery Brier | Test Brier | Test AUC | Test AP | Test gap, pp |
|---|---:|---:|---:|---:|---:|"""
    text = [title]
    for name, label in NAMES.items():
        a, b = dev["methods"][name], test["methods"][name]
        text.append(f"| {label} | {a['brier']:.4f} | {b['brier']:.4f} | {b['roc_auc']:.3f} | "
                    f"{b['pr_auc_average_precision']:.3f} | {100*b['calibration_gap']:+.1f} |")
    text.append(f"""
## Referral counts on the same {test['n']} held-out specimens

All counts use the [same reference calls](trackA_a23_confirmation/aggregate.json), including {test['events']} whole-gene losses. Both [sets of thresholds](trackA_a23_release/policy.json) came from discovery. The original rule targets 90% recall. The buffered rule targets 95% within the discovery budget. Ties are included. A constant prevalence estimate can select everyone or no one. The [protocol](../paper/trackA_a23_prereg_R_2026-12-12.md) defines the fallback.

| Method | Original first | Found | Missed | Deferred | Buffered first | Found | Missed | Deferred |
|---|---:|---:|---:|---:|---:|---:|---:|---:|""")
    for name, label in NAMES.items():
        r = test["methods"][name]
        counts = [str(r[t][k]) for t in ("original", "guarded")
                  for k in ("referrals", "true_positive", "missed", "avoided")]
        text.append("| " + label + " | " + " | ".join(counts) + " |")

    text.append("""
## Paired gain and the separate split-locus claim

Gain equals the row method's Brier minus the named model's Brier. Positive favors the named model. The [test output](trackA_a23_confirmation/aggregate.json) supplies means, paired 95% percentile intervals from 5,000 patient resamples of fixed predictions, and the one-sided sign tests. The [discovery selection](trackA_a23_selection.json) supplies the earlier comparison. A win requires an individual reduction strictly above 0.02. The [superiority rule](../paper/trackA_a23_prereg_R_2026-12-12.md) required passing every original baseline. The last rows are explanatory controls. The discovery stop already precluded a superiority claim.

| Method | Test gain of frozen rule [95% interval] | Discovery split gain | Test split gain [95% interval] | Test split wins | Sign p |
|---|---:|---:|---:|---:|---:|""")
    for name, label in NAMES.items():
        r = test["methods"][name]
        z = r["bootstrap95"]
        selected = f"{r['selected_brier_gain']:.4f} [{interval(z['gain_selected_over_method'])}]"
        if name == test["primary"]:
            selected = "Self"
        if name == "split":
            text.append(f"| {label} | {selected} | Self | Self | — | — |")
            continue
        g = test["split_vs_other"][name]
        split = f"{g['mean_brier_gain']:.4f} [{interval(z['gain_split_over_method'])}]"
        text.append(f"| {label} | {selected} | {dev['split_vs_other'][name]['mean_brier_gain']:.4f} "
                    f"| {split} | {g['margin_wins']} | {g['sign_p']:.4g} |")
    text.append("""
Intervals describe these frozen scores. They do not include uncertainty from refitting, choosing the pipeline or changing institutions. The [paired audit](trackA_a23_readback.json) records which method uniquely found a loss as aggregate counts. The [workload audit](trackA_a23_workload.json) checks gains, sign tails and the effect of mixed calls on the archive queue.

[Return to the result](../paper/trackA_a23_result_2026-12-13.md)""")
    return "\n".join(text) + "\n"


def export():
    all_rows = list(rows())
    with CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(all_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_rows)
    SUPPLEMENT.write_text(supplement(), encoding="utf-8")
    with CSV.open(encoding="utf-8", newline="") as stream:
        restored = list(csv.DictReader(stream))
    check(len(restored) == 4*len(NAMES), "Missing aggregate table rows")
    for before, after in zip(all_rows, restored):
        check({k: "" if v is None else str(v) for k, v in before.items()} == after, "CSV drift")
    for item in restored:
        check(int(item["missed"]) + int(item["true_positive"]) == int(item["events"]) and
              int(item["referrals"]) + int(item["deferred"]) == int(item["n"]), "Bad counts")
    check(SUPPLEMENT.read_text(encoding="utf-8") == supplement(), "Markdown drift")
    print(f"Reproduced {len(restored)} rows and all benchmark tables")


if __name__ == "__main__":
    export()
