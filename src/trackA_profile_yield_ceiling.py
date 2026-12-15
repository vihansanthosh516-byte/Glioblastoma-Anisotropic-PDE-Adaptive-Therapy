"""Post-hoc discovery ceiling at identical realized yield. It uses labels to select subsets."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import logit

from trackA_profile_identities import intercept_profile
from trackA_profile_opportunity import batches, batch_widths, discovery

OUT = Path(__file__).resolve().parents[1] / "output"


def analyze(cache):
    labels, predictions, folds, qc, selection = discovery(cache)
    model = "genome"  # Illustration already specified in the earlier protocol.
    details = []
    for i, fold in enumerate(folds):
        scores = predictions[model][fold]
        order = np.argsort(-scores, kind="stable")
        logits = logit(np.clip(scores[order], 1e-6, 1 - 1e-6))
        selected, tails, unknown = batches(len(fold))
        realized = labels[fold][order][selected].sum(axis=1)
        yield_first = int(realized[0])
        safe = realized >= yield_first
        assert safe[0] and tails[0]
        expected = scores[order][selected].sum(axis=1)
        width_without = []
        width_with = []
        for slope in (.8, 1.2):
            profile, _ = intercept_profile(logits[None, :], slope)
            none, high, low = [batch_widths(logits, profile[0], u) for u in unknown]
            width_without.append(none)
            width_with.extend([high, low])
        options = {"all": safe, "tails": safe & tails, "all_with_old_nominal_floor": safe & (expected >= .90*expected[0]-1e-12)}
        for h, widths in enumerate((width_without, width_with)):
            w = np.maximum.reduce(widths)
            best = {k: float(w[mask].min()) for k, mask in options.items()}
            best["highest_risk_first"] = float(w[0])
            assert best["all"] <= min(best.values()) + 1e-9
            assert best["tails"] <= best["highest_risk_first"] + 1e-9
            details.append(dict(fold=i, allowed_failures=h, n=int(len(fold)),
                                attempts=len(fold)//2, required_realized_yield=yield_first,
                                all_batches=len(selected), batches_preserving_realized_yield=int(safe.sum()),
                                best_width=best,
                                oracle_gain_vs_yield_first=(best["highest_risk_first"]-best["all"])/best["highest_risk_first"],
                                oracle_gain_vs_yield_matched_tails=(best["tails"]-best["all"])/best["tails"]))
    summaries = []
    for h in (0, 1):
        rows = [r for r in details if r["allowed_failures"] == h]
        gains = [r["oracle_gain_vs_yield_matched_tails"] for r in rows]
        summaries.append(dict(allowed_failures=h, folds=len(rows),
                              improved_folds=sum(g>1e-8 for g in gains),
                              median_relative_gain=float(np.median(gains)),
                              largest_relative_gain=max(gains),
                              seats=sum(r["attempts"] for r in rows),
                              matched_zeros=sum(r["required_realized_yield"] for r in rows)))
    return dict(purpose="Post-hoc bound, not an implementable prospective selection rule. No new validation.",
                input="PDC000204 original out-of-fold genome-wide predictions", model=model,
                n=len(labels), excluded_mixed=qc["dna_dispositions"]["mixed"],
                original_predictions_sha256=selection["all_oof_digest"],
                original_labels_sha256=qc["label_digest"], summaries=summaries, details=details,
                caveats="Every examined subset can use the already-known labels to enforce the yield floor. These examples say how much better the width could get if we already knew all labels. The oracle confers no guarantee on unseen data.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    args = parser.parse_args()
    assert __debug__
    result = analyze(args.cache)
    output = OUT / "trackA_profile_yield_ceiling.json"
    output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", "utf8")
    assert result == json.loads(output.read_text("utf8"))
    print(result["summaries"])
