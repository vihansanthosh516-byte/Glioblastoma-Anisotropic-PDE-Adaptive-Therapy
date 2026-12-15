"""Calculate a design ceiling using saved PDC000204 discovery folds. No fitting or new data."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.special import logit
from sklearn.model_selection import StratifiedKFold

from trackA_a23_rna import roster, verified
from trackA_a23_labels import decode
from trackA_a23_decision import SEED
from trackA_profile_identities import intercept_profile, reduced_width

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
WIDTH_TOLERANCE = 1e-8


def read(name):
    return json.loads((OUT / f"trackA_a23_{name}.json").read_text("utf8"))


def discovery(cache):
    qc, selection = read("discovery_qc"), read("selection")
    scores_file = cache / ("folds-" + qc["label_digest"][:14]) / "all_oof.npz"
    assert sha256(scores_file.read_bytes()).hexdigest() == selection["all_oof_digest"]
    targets = []
    for i, row in enumerate(roster()):
        file = cache / "dna-dev" / row["dna"]["uuid"]
        assert verified(file, row["dna"])
        call = decode(file)[0]
        if call in ("zero", "one", "two", "retained"):
            targets.append((i, int(call == "zero")))
        else:
            assert call == "mixed"
    assert sha256(np.asarray(targets, dtype="<i8").tobytes()).hexdigest() == qc["label_digest"]
    y = np.asarray([label for _, label in targets])
    with np.load(scores_file, allow_pickle=False) as cache_file:
        scores = {name: cache_file[name] for name in cache_file.files}
    assert all(values.shape == y.shape for values in scores.values())
    cv = StratifiedKFold(5, shuffle=True, random_state=SEED)
    folds = [held for _, held in cv.split(np.arange(len(y)), y)]
    assert np.array_equal(np.sort(np.concatenate(folds)), np.arange(len(y)))
    return y, scores, folds, qc, selection


def batches(n):
    k = n // 2
    selected = np.asarray(list(combinations(range(n), k)))
    mask = np.ones((len(selected), n), dtype=bool)
    mask[np.arange(len(selected))[:, None], selected] = False
    deferred = np.where(mask)[1].reshape(len(selected), n - k)
    two_tails = (np.diff(deferred, axis=1) == 1).all(axis=1)
    assert two_tails.sum() == k + 1 and two_tails[0]
    unknown = [
        deferred,
        np.sort(np.column_stack([deferred, selected[:, 0]]), axis=1),
        np.sort(np.column_stack([deferred, selected[:, -1]]), axis=1),
    ]
    return selected, two_tails, unknown


def batch_widths(logits, profile, missing):
    # Positions are in descending predicted risk order.
    unknown = logits[missing]
    n, m = len(logits), unknown.shape[1]
    high = np.column_stack([np.zeros(len(unknown)), unknown.cumsum(axis=1)])
    low = np.column_stack([np.zeros(len(unknown)), unknown[:, ::-1].cumsum(axis=1)])
    j = np.arange(m + 1)
    high_prefix = np.maximum.accumulate(high - profile[j], axis=1)
    first = (high_prefix[:, np.minimum(j, m-j)] + profile[j] - low).max(axis=1)
    low_prefix = np.maximum.accumulate(-low - profile[n-j], axis=1)
    q = j[1:]
    second = (high[:, q] + profile[n-q] + low_prefix[:, np.minimum(q-1, m-q)]).max(axis=1)
    result = np.maximum(first, second)
    for i in (0, len(missing) // 2, len(missing)-1):
        check = reduced_width(logits[None, ::-1], profile[None, :], n-1-missing[i])[0]
        assert abs(result[i] - check) < 1e-9
    assert np.isfinite(result).all() and result.min() >= -WIDTH_TOLERANCE
    return result


def allocate(probabilities, selected, two_tails, unknown):
    order = np.argsort(-probabilities, kind="stable")
    p = probabilities[order]
    logits = logit(np.clip(p, 1e-6, 1-1e-6))
    if not np.ptp(logits):
        return []
    nominal = p[selected].sum(axis=1)
    assert abs(nominal.max()-nominal[0]) < 1e-10
    minimum = .90 * nominal[0]
    feasible = nominal >= minimum-1e-12
    widths = [[], []]
    for slope in (.8, 1.2):
        profile, _ = intercept_profile(logits[None, :], slope)
        none, high, low = [batch_widths(logits, profile[0], u) for u in unknown]
        widths[0].append(none)
        widths[1].extend([high, low])
    result = []
    for failures, possible_widths in enumerate(widths):
        width = np.maximum.reduce(possible_widths)

        def choose(valid):
            options = np.flatnonzero(valid & (width <= width[valid].min()+WIDTH_TOLERANCE))
            return int(options[nominal[options].argmax()])

        indices = dict(top=0, tails=choose(feasible & two_tails), all=choose(feasible))
        assert width[indices["all"]] <= width[indices["tails"]]+WIDTH_TOLERANCE
        information = {}
        for name, index in indices.items():
            information[name] = dict(width=float(width[index]), nominal=float(nominal[index]))
        result.append((failures, information, {key: order[selected[i]] for key, i in indices.items()}))
    return result


def run(cache):
    y, scores, folds, qc, selection = discovery(cache)
    sizes = {len(fold): batches(len(fold)) for fold in folds}
    results, unavailable = [], []
    for model, prob in sorted(scores.items()):
        for i, fold in enumerate(folds):
            p = prob[fold]
            if not (np.isfinite(p).all() and ((p >= 0) & (p <= 1)).all()):
                unavailable.append(dict(model=model, fold=i, reason="invalid probabilities"))
                continue
            options = allocate(p, *sizes[len(fold)])
            if not options:
                unavailable.append(dict(model=model, fold=i, reason="identical clipped logits"))
                continue
            # Only inspect outcomes after allocation. Do not simulate a specific failed assay.
            labels = y[fold]
            for h, information, choices in options:
                k = len(fold)//2
                for key, positions in choices.items():
                    assert len(set(positions)) == k
                    information[key]["confirmed"] = int(labels[positions].sum())
                changes = {}
                for key in ("top", "tails"):
                    entering = set(choices["all"])-set(choices[key])
                    leaving = set(choices[key])-set(choices["all"])
                    gain = information[key]["width"]-information["all"]["width"]
                    found = int(sum(labels[j] for j in entering))
                    lost = int(sum(labels[j] for j in leaving))
                    assert found-lost == information["all"]["confirmed"]-information[key]["confirmed"]
                    changes[key] = dict(entrants=len(entering), zeros_gained=found, zeros_lost=lost,
                                        absolute_width_gain=gain, strict_gain=gain>WIDTH_TOLERANCE,
                                        relative_width_gain=gain/information[key]["width"]
                                        if information[key]["width"] > 0 else None)
                results.append(dict(model=model, fold=i, failures=h, n=len(fold), capacity=k,
                                    policies=information, changes=changes))
        print(model, flush=True)
    assert len(results)+2*len(unavailable) == 2*len(scores)*len(folds)
    summary = []
    for model in sorted(scores):
        for failures in (0, 1):
            rows = [r for r in results if r["model"] == model and r["failures"] == failures]
            if not rows:
                continue
            item = dict(model=model, failures=failures, folds=len(rows),
                        attempts=sum(r["capacity"] for r in rows),
                        confirmed={p:sum(r["policies"][p]["confirmed"] for r in rows)
                                   for p in ("top", "tails", "all")}, comparators={})
            for key in ("top", "tails"):
                changes = [r["changes"][key] for r in rows]
                gains = [c["relative_width_gain"] for c in changes if c["relative_width_gain"] is not None]
                item["comparators"][key] = dict(improved_folds=sum(c["strict_gain"] for c in changes),
                    median_relative_width_gain=float(np.median(gains)) if gains else None,
                    min_relative_width_gain=min(gains, default=None),
                    max_relative_width_gain=max(gains, default=None),
                    entrants=sum(c["entrants"] for c in changes),
                    zeros_gained=sum(c["zeros_gained"] for c in changes),
                    zeros_lost=sum(c["zeros_lost"] for c in changes))
            summary.append(item)
    return dict(stage="Exploratory discovery arithmetic. No fitted candidate or confirmation.",
                source="PDC000204", n=len(y), zeros=int(y.sum()), mixed_excluded=qc["dna_dispositions"]["mixed"],
                labels_sha256=qc["label_digest"], oof_sha256=selection["all_oof_digest"],
                slopes=[.8, 1.2], nominal_yield_fraction=.90, summary=summary, unavailable=unavailable,
                folds=[len(fold) for fold in folds], details=results,
                limitations="Each fold shares training data with other folds. Confirmed counts are historical and exclude mixed calls. The width is measured for fixed slope score values on the given queue. It does not establish calibration, clinical benefit or external performance.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    params = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled")
    data = run(params.cache)
    path = OUT / "trackA_profile_opportunity.json"
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", "utf8")
    assert data == json.loads(path.read_text("utf8"))
    print([r for r in data["summary"] if r["model"] == "genome"])


if __name__ == "__main__":
    main()
