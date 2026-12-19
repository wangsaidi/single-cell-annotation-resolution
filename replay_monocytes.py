"""Reconstruct IFNB monocyte comparisons using only S7F, S7G, S7Q and S7T.

Run with a supplementary workbook as the sole positional argument. The JSON
separates observed membership, retrospective upper bounds and calibration.
No fitted model, per-cell records or saved calibration scores are required.
The two indicator flags retain CD14 and CD16 membership, ignoring other types.
The reference population is fixed to known monocytes throughout.
"""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
from statistics import mean
from zipfile import BadZipFile

from openpyxl import load_workbook
from openpyxl.utils import range_boundaries
from openpyxl.utils.exceptions import InvalidFileException


LABELS = ("CD14 Mono", "CD16 Mono")
PATTERNS = {(0, 0): "neither", (1, 0): "CD14 only", (0, 1): "CD16 only", (1, 1): "both"}
REPORTS = ("complete_sets", "two_indicators")
POLICIES = ("abstain", "majority")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def section(wb, name, width):
    """Use workbook-level names so changes in page layout do not shift indices."""
    area, = wb.defined_names["Table_" + name].destinations
    sheet, span = area
    left, top, right, bottom = range_boundaries(span)
    require(right - left + 1 == width and top < bottom, f"{name}: invalid range")
    yield from wb[sheet].iter_rows(min_row=top + 1, max_row=bottom, min_col=left,
                                    max_col=right, values_only=True)


def total(pairs):
    a = b = 0
    for x, y in pairs:
        a += x
        b += y
    return a, b


def regroup(counts, key):
    """Sum (CD14, CD16) reference counts after changing the output definition."""
    grouped = defaultdict(list)
    for state, pair in counts.items():
        grouped[key(state)].append(pair)
    return {k: total(v) for k, v in grouped.items()}


def ceiling(pair, flags):
    """Maximum possible matches under free and active-only relabelling."""
    x, y = pair
    return max(x, y), max(x * flags[0], y * flags[1])


def observed(sets, pooled):
    """Contrast focal membership in panel d2 with genuinely unique candidates."""
    view = {}
    for k, label in enumerate(LABELS):
        keys = [s for s, active in sets.items() if label in active and LABELS[1-k] not in active]
        focal = sum(pooled[s][k] for s in keys)
        unique = sum(pooled[s][k] for s in keys if len(sets[s]) == 1)
        view[label] = dict(reference=total(pooled.values())[k], focal_only=focal,
                           unique_correct=unique, with_other_candidates=focal - unique)
    return view


def read_counts(wb):
    sets, flags, pooled = {}, {}, {}
    for s, row in enumerate(section(wb, "S7F", 6), 1):
        active, focal, x, y, free, eligible = row
        labels = frozenset(json.loads(active))
        require(labels not in sets.values(), f"S7F: duplicate state {s}")
        require(labels.intersection(LABELS) == set(json.loads(focal)), f"S7F: focal set {s}")
        flags[s] = tuple(int(t in labels) for t in LABELS)
        require(ceiling((x, y), flags[s]) == (free, eligible), f"S7F: ceiling {s}")
        sets[s], pooled[s] = labels, (x, y)

    patterns = {}
    for key, name in PATTERNS.items():
        cells = [p for s, p in pooled.items() if flags[s] == key]
        free, eligible = total(ceiling(p, key) for p in cells)
        pfree, pelig = ceiling(total(cells), key)
        patterns[name] = (*total(cells), len(cells), free, pfree, eligible, pelig)
    for name, *values in section(wb, "S7G", 8):
        require(tuple(values) == patterns.pop(name), f"S7G: {name}")
    require(not patterns, "S7G: missing patterns")

    folds = {}
    for f, s, a, b, x, y, n in section(wb, "S7Q", 7):
        require((f, s) not in folds and flags[s] == (a, b), f"S7Q: invalid fold/state {f}/{s}")
        require(type(x) is type(y) is int and min(x, y) >= 0 and x+y == n > 0,
                f"S7Q: invalid counts {f}/{s}")
        folds[f, s] = x, y
    require(regroup(folds, lambda fs: fs[1]) == pooled, "S7F and S7Q disagree")
    require({f for f, s in folds} == set(range(1, 6)), "Expected five folds")

    halves = defaultdict(dict)
    for rep, f, s, x, y in section(wb, "S7T", 5):
        require((f, s) not in halves[rep], f"S7T: duplicate key {rep}/{f}/{s}")
        require(type(x) is type(y) is int and 0 <= x <= folds[f, s][0] and 0 <= y <= folds[f, s][1],
                f"S7T: invalid counts {rep}/{f}/{s}")
        halves[rep][f, s] = x, y
    require(set(halves) == set(range(100)), "S7T: expected repeats 0 through 99")
    sizes = regroup(folds, lambda fs: fs[0])
    for rep, half in halves.items():
        require(half.keys() == folds.keys(), f"S7T: missing rows for repeat {rep}")
        for f, pair in regroup(half, lambda fs: fs[0]).items():
            require(sum(pair) == sum(sizes[f]) // 2, f"S7T: half size {rep}/{f}")
    return sets, flags, pooled, folds, halves


def bounds(folds, flags, keep_fold):
    output = {}
    for report in REPORTS:
        def key(fs):
            f, s = fs
            return (f if keep_fold else None, s if report == REPORTS[0] else None, flags[s])
        groups = regroup(folds, key)
        free, eligible = total(ceiling(counts, k[2]) for k, counts in groups.items())
        output[report] = dict(groups=len(groups), unrestricted=free, active_only=eligible)
    return output


def prediction(local, available, policy):
    """Tie order is CD14 then CD16. Unseen states use the calibration fold or abstain."""
    if not sum(local):
        if policy == "abstain" or not sum(available):
            return 2
        local = available
    return int(local[1] > local[0])


def evaluate(counts, policy, first=None):
    """Encode calibration as a 2 x 3 confusion matrix (last column: abstention).

    Without a split, remove each target from both the local state and the fold
    before choosing a label. With a split, exchange calibration and target halves.
    """
    matrix = [[0, 0, 0], [0, 0, 0]]
    unseen = 0
    if first is None:
        totals = regroup(counts, lambda k: k[0])
        for (f, state), pair in counts.items():
            for k, weight in enumerate(pair):
                if not weight:
                    continue
                local, available = list(pair), list(totals[f])
                local[k] -= 1
                available[k] -= 1
                unseen += weight if not sum(local) else 0
                matrix[k][prediction(local, available, policy)] += weight
    else:
        second = {key: (x-first[key][0], y-first[key][1]) for key, (x, y) in counts.items()}
        for train, test in ((first, second), (second, first)):
            available = regroup(train, lambda k: k[0])
            for key, pair in test.items():
                pred = prediction(train[key], available[key[0]], policy)
                unseen += sum(pair) if not sum(train[key]) else 0
                for k in (0, 1):
                    matrix[k][pred] += pair[k]
    (a, b, c), (d, e, g) = matrix
    n14, n16 = map(sum, matrix)
    require((n14, n16) == total(counts.values()), "Incomplete calibration coverage")
    return dict(unseen=unseen, abstentions=c + g, matches=a + e, correct_CD14=a, correct_CD16=e,
                called_CD16=b + e, BA_percent=50*(a/n14 + e/n16), confusion=matrix)


def summarize(repeats, n16):
    """Summarize paired repetitions, retaining the complete-minus-indicator sign."""
    out = {}
    for report in REPORTS:
        scores = [r[report] for r in repeats]
        out[report] = {"mean_" + k: round(mean(s[k] for s in scores), 6)
                       for k in scores[0] if k != "confusion"}
        out[report]["CD16_below_reference"] = sum(s["called_CD16"] < n16 for s in scores)
        out[report]["CD16_above_reference"] = sum(s["called_CD16"] > n16 for s in scores)
    pairs = [(r[REPORTS[0]], r[REPORTS[1]]) for r in repeats]
    diff = [a["matches"] - b["matches"] for a, b in pairs]
    out["complete_minus_indicators"] = dict(
        mean_matches=mean(diff), min_matches=min(diff), max_matches=max(diff),
        wins=sum(x > 0 for x in diff), ties=diff.count(0), losses=sum(x < 0 for x in diff),
        fewer_correct_CD16=sum(a["correct_CD16"] < b["correct_CD16"] for a, b in pairs),
        more_correct_CD14=sum(a["correct_CD14"] > b["correct_CD14"] for a, b in pairs))
    return out


def replay(path, details=False):
    wb = load_workbook(path, data_only=True, read_only=True)
    try:
        sets, flags, pooled, folds, halves = read_counts(wb)
    finally:
        wb.close()
    result = {
        "workbook_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "inputs": ["S7F", "S7G", "S7Q", "S7T"],
        "observed_membership_d2": observed(sets, pooled),
        "retrospective_maximum_matches": {"pooled": bounds(folds, flags, False),
                                          "within_fold": bounds(folds, flags, True)},
        "confusion_key": {"reference_rows": ["CD14", "CD16"],
                          "predicted_columns": ["CD14", "CD16", "abstain"]},
        "leave_one_out": {}, "reciprocal_half_splits": {"repeats": len(halves)}
    }

    def reports(counts):
        return {REPORTS[0]: counts, REPORTS[1]: regroup(counts, lambda k: (k[0], flags[k[1]]))}

    full = reports(folds)
    for policy in POLICIES:
        loo = {key: evaluate(data, policy) for key, data in full.items()}
        by_fold = {}
        for fold in sorted({f for f, s in folds}):
            by_fold[fold] = {key: evaluate({k: v for k, v in data.items() if k[0] == fold}, policy)
                             for key, data in full.items()}
        loo["fold_match_differences_complete_minus_indicators"] = {
            f: r[REPORTS[0]]["matches"] - r[REPORTS[1]]["matches"] for f, r in by_fold.items()}
        if details:
            loo["folds"] = by_fold
        result["leave_one_out"][policy] = loo
        repeats = []
        for rep in sorted(halves):
            first = reports(halves[rep])
            repeats.append({key: evaluate(data, policy, first[key]) for key, data in full.items()})
        summary = summarize(repeats, total(pooled.values())[1])
        if details:
            summary["repeat_by_id"] = dict(enumerate(repeats))
        result["reciprocal_half_splits"][policy] = summary
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("--details", action="store_true", help="Include fold and repeat matrices")
    args = parser.parse_args()
    try:
        result = replay(args.workbook, args.details)
    except (OSError, LookupError, ValueError, TypeError, ArithmeticError, BadZipFile,
            InvalidFileException) as exc:
        parser.error(f"Cannot replay counts: {exc}")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
