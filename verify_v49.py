"""Reconstruct results from saved aggregate counts in Supplementary Tables.xlsx.

Read-only. Excel formula results must be cached. Output is JSON on stdout.
All differences compare complete AUCell sets minus two subtype indicators.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import comb, isclose
from pathlib import Path
from statistics import mean
from zipfile import BadZipFile

import openpyxl
from openpyxl.utils.exceptions import InvalidFileException

from resolution import ceilings, collapse
from table_sections import read_section
from cluster_records import summary as cluster_summary


LABELS = ("CD14 Mono", "CD16 Mono")
REPORTS = ("Complete sets", "Two indicators")
POLICIES = ("Abstain", "Majority")
REPEATS = range(100)


def require(ok, where):
    if not ok:
        raise ValueError(f"Missing or inconsistent values in {where}")


def compare(saved, computed, where):
    """Counts must match exactly. Tolerate rounding of cached proportions."""
    for i, (x, y) in enumerate(zip(saved, computed, strict=True)):
        same = x == y if isinstance(y, int) else (
            isinstance(x, (int, float)) and isclose(x, y, abs_tol=1e-9, rel_tol=1e-10))
        require(same, f"{where}, field {i + 1} (saved {x}, calculated {y})")


def index(rows, width, name):
    result = {row[:width]: row[width:] for row in rows}
    require(len(result) == len(rows), f"{name} keys")
    return result


def voting(rows):
    groups = defaultdict(dict)
    for ds, rule, cat, n, calls, tp, recall, f1 in rows("S3B"):
        require(0 <= tp <= min(n, calls) and n > 0 and rule not in groups[ds, cat], "S3B")
        compare((recall, f1), (tp / n, 2 * tp / (n + calls)), "S3B recall and F1")
        groups[ds, cat][rule] = (n, calls, tp, recall, f1)
    changes, lost = Counter(), []
    for both in groups.values():
        require(set(both) == {"raw", "vote"}, "S3B decisions")
        raw, vote = both["raw"], both["vote"]
        require(raw[0] == vote[0], "S3B support")
        changes[(vote[2] > raw[2]) - (vote[2] < raw[2])] += 1
        if raw[2] and not vote[2]:
            lost.append(raw[0])
    clusters = defaultdict(Counter)
    for (ds, _), (n, _, best, _, raw, vote, rescued, missed, *_) in index(rows("S3C"), 2, "S3C").items():
        require(raw + rescued - missed == vote <= best <= n, "S3C counts")
        clusters[ds].update(n=n, clusters=1, best=best, raw=raw, vote=vote,
                            rescued=rescued, lost=missed)
    summary = rows("S3A")
    require(len(summary) == len(clusters) and
            {r[0] for r in summary} == set(clusters) == {ds for ds, _ in groups}, "S3 datasets")
    for row in summary:
        ds, n, k, types = row[:4]
        z = clusters[ds]
        compare((n, k, row[25], *row[8:10]), (z["n"], z["clusters"], z["best"],
                                               z["rescued"], z["lost"]), "S3A/C")
        for rule, col in (("raw", 10), ("vote", 13)):
            part = [v[rule] for (d, _), v in groups.items() if d == ds]
            ref, calls, tp, recall, f1 = zip(*part)
            require(len(part) == types and sum(ref) == n and sum(calls) <= n
                    and sum(tp) == z[rule], f"S3B/C {ds} {rule}")
            compare(row[col:col+3], (sum(tp) / n, mean(f1), mean(recall)), f"S3A {ds} {rule}")
    totals = sum(clusters.values(), Counter())
    return dict(dataset_types=len(groups), decreased=changes[-1], increased=changes[1],
                unchanged=changes[0], lost_all=len(lost),
                lost_support_range=[min(lost), max(lost)] if lost else [],
                rescued=totals["rescued"], lost=totals["lost"])


def populations(rows):
    # Both Silver workflows issue one call per cell, so counts must sum to N.
    data = {name: {} for name in ("scANVI", "scSorter")}
    for ds, cat, n, _, _, _, _, _, tp, calls, f1, _, recall, *_ in rows("S4B"):
        if ds == "Silver":
            compare((recall, f1), (tp / n, 2 * tp / (n + calls)), "S4B Silver")
            data["scANVI"][cat] = n, tp, calls
    for ds, method, cat, n, tp, fp, fn, recall, f1, calls, *_ in rows("S5C"):
        if ds == "Silver" and method == "scSorter":
            require(tp + fp == calls and tp + fn == n, "S5C Silver")
            compare((recall, f1), (tp / n, 2 * tp / (n + calls)), "S5C Silver")
            data[method][cat] = n, tp, calls
    require(len({tuple(sorted((k, t[0]) for k, t in d.items())) for d in data.values()}) == 1,
            "S4B/S5C Silver reference counts")
    silver = {}
    for name, types in data.items():
        support, overlap, calls = zip(*types.values())
        n = sum(support)
        require(n == sum(calls), f"{name} Silver totals")
        tv = sum(abs(x-y) for x, y in zip(support, calls)) / (2*n)
        error = 1 - sum(overlap)/n
        require(tv <= error, f"{name} Silver variation")
        silver[name] = dict(cells=n, error_pct=round(100*error, 2), tv_pct=round(100*tv, 2),
                            Treg_reference_overlap_calls=types["CD4+/CD25 T Reg"])
    beta = index(rows("S4F"), 2, "S4F")
    for (cohort, label), v in beta.items():
        compare((v[2], v[4]), (v[1]/v[0], v[3]/v[0]), "S4F fractions")
        if label == "All scSorter":
            for i in (0, 1, 3):
                require(v[i] == beta[cohort, "Both workflows"][i] +
                        beta[cohort, "scSorter only"][i], "S4F beta calls")
        if cohort == "Full cohort":
            for i in (0, 1, 3):
                require(v[i] == beta["Displayed subset", label][i] +
                        beta["Remaining cells", label][i], "S4F cohorts")
    shared, all_calls = (beta["Full cohort", k] for k in ("Both workflows", "All scSorter"))
    pancreas = dict(shared=shared[0], extra=all_calls[0]-shared[0],
                    extra_Ins2=all_calls[1]-shared[1],
                    Ins2_change_pp=round(100*(all_calls[2]-shared[2]), 2))
    return dict(Silver=silver, PANCREAS=pancreas)


def naming(rows):
    by_method = index(rows("S6A"), 2, "S6A")
    clusters = ordered = 0
    datasets = set()
    for ds, used, n, same, groups, match, genes, *_ in rows("S6C"):
        if used == "Yes":
            require(ds not in datasets and same == "Yes" and 0 <= match <= genes <= groups,
                    "S6C shared inputs")
            datasets.add(ds)
            for name in ("AICellType", "GPTCelltype"):
                require(by_method[ds, name][:2] == (n, groups), "S6A/C cluster totals")
            clusters += groups
            ordered += match
    require(len(by_method) == 2 * len(datasets), "S6A/C datasets")
    return dict(matched_clusters=clusters, identical_ordered_lists=ordered)


def objectives(rows):
    """Check every exact tie and both objective trade-offs from positive counts."""
    counts = defaultdict(lambda: defaultdict(dict))
    for ds, name, state, cls, n, _ in rows("S7H"):
        block = counts[ds, name][state]
        require(n > 0 and cls not in block, "S7H positive counts")
        block[cls] = n
    saved = index(rows("S7D"), 2, "S7D")
    require(set(saved) == set(counts), "S7D/H comparisons")
    incompatible = states = conflicts = 0
    for key, blocks in counts.items():
        labels = sorted({k for block in blocks.values() for k in block})
        matrix = [[block.get(k, 0) for k in labels] for block in blocks.values()]
        c = ceilings(matrix)
        v = saved[key]
        require(Fraction(v[8]) == c["balanced_accuracy"], f"S7D exact BA {key}")
        compare((*v[:8], v[9], *v[11:]),
                (c["cells"], len(labels), len(matrix), sum(sum(a) == 1 for a in matrix),
                 c["max_matches"], c["min_errors"], c["accuracy"], c["balanced_accuracy"],
                 int(c["joint_optimum"]), c["incompatible_states"], c["max_ba_at_max_accuracy"],
                 c["max_accuracy_at_max_ba"], c["ba_loss_pp"], c["accuracy_loss_pp"]),
                f"S7D/H {key}")
        incompatible += not c["joint_optimum"]
        states += len(blocks)
        conflicts += c["incompatible_states"]
    return dict(comparisons=len(saved), no_joint_optimum=incompatible,
                states=states, incompatible_states=conflicts)


def by_report(blocks, projected):
    """Pool complete states by CD14/CD16 flags only when requested."""
    if projected:
        return collapse(blocks.values(), ((f, ab) for f, _, ab in blocks))
    return {(f, s): values for (f, s, _), values in blocks.items()}


def permutation(rows, pooled, totals):
    """Sum hypergeometric expectations over sets within each fixed pattern."""
    projection = index(rows("S7G"), 1, "S7G")
    saved = index(rows("S7J"), 1, "S7J")
    grand = []
    for ab, label in zip(((0, 0), (1, 0), (0, 1), (1, 1)),
                         ("neither", "CD14 only", "CD16 only", "both")):
        parts = [p for (_, flags), p in pooled.items() if flags == ab]
        x, y = map(sum, zip(*parts))
        def active(a, b):
            return max(a*ab[0], b*ab[1])
        def scores(a, b):
            return max(a, b), 50 * max(a/totals[0], b/totals[1])
        base, base_ba = scores(x, y)
        full = sum(max(p) for p in parts)
        compare(projection[label,], (x, y, len(parts), full, base,
                                      sum(active(*p) for p in parts), active(x, y)), "S7G")
        exp, exp_ba = -base, -base_ba
        for size, multiplicity in Counter(map(sum, parts)).items():
            for i in range(max(0, size-y), min(size, x)+1):
                probability = comb(x, i) * comb(y, size-i) / comb(x+y, size)
                hits, ba = scores(i, size-i)
                exp += multiplicity * probability * hits
                exp_ba += multiplicity * probability * ba
        values = (x, y, len(parts), sum(sum(p) == 1 for p in parts), full-base,
                  exp, sum(scores(*p)[1] for p in parts) - base_ba, exp_ba)
        compare(saved[label,], values, f"S7J {label}")
        grand.append(values)
    total = tuple(map(sum, zip(*grand)))
    compare(saved["Total",], total, "S7J totals")
    return dict(pooled_gain=total[4], expected_gain=round(total[5], 6))


def set_counts(rows):
    # S7Q indexes the S7F records from one. Each identity has fixed subtype flags.
    sets = rows("S7F")
    blocks = {}
    seen = set()
    for f, s, a, b, x, y, n in rows("S7Q"):
        require((f, s) not in seen and 1 <= s <= len(sets) and min(x, y) >= 0
                and x+y == n > 0, "S7Q state counts")
        seen.add((f, s))
        blocks[f, s, (a, b)] = x, y
    pooled = collapse(blocks.values(), ((s, ab) for _, s, ab in blocks))
    require(len(pooled) == len(sets), "S7Q/F pooled states")
    for s, (complete, focal, x, y, free, active) in enumerate(sets, 1):
        labels = set(json.loads(complete))
        a, b = (int(label in labels) for label in LABELS)
        require(set(json.loads(focal)) == labels.intersection(LABELS)
                and pooled[s, (a, b)] == [x, y], "S7F/Q labels and counts")
        compare((free, active), (max(x, y), max(a*x, b*y)), "S7F ceilings")
    return blocks, pooled


def leave_one_out(rows, blocks):
    """Remove the target before choosing either the local or fallback majority."""
    saved = index(rows("S7R"), 3, "S7R")
    fold_totals = collapse(blocks.values(), (f for f, _, _ in blocks))
    indicator = by_report(blocks, True)
    calculated = {}
    for projected, name in enumerate(REPORTS):
        counts = by_report(blocks, projected)
        for policy in POLICIES + (() if projected else ("Indicators",)):
            records = {f: list(total) + [0]*6 for f, total in fold_totals.items()}
            for (f, s, ab), (x, y) in blocks.items():
                v = records[f]
                if not projected:
                    v[2] += max(x, y)
                    v[3] += max(x*ab[0], y*ab[1])
                for k, support in enumerate((x, y)):
                    if not support:
                        continue
                    train = counts[f, ab if projected else s]
                    if sum(train) == 1:
                        v[4] += support
                        if policy == "Indicators":
                            train = indicator[f, ab]
                        if policy == "Majority":
                            train = fold_totals[f]
                    if sum(train) == 1:
                        v[5] += support
                    elif int(train[1] - (k == 1) > train[0] - (k == 0)) == k:
                        # CD14 comes first in the archived tie order.
                        v[6+k] += support
            if projected:
                for (f, ab), (x, y) in counts.items():
                    records[f][2] += max(x, y)
                    records[f][3] += max(x*ab[0], y*ab[1])
            totals = tuple(map(sum, zip(*records.values())))
            calculated[name, policy] = totals
            records[None] = totals
            for f, v in records.items():
                key = (f"Fold {f}" if f is not None else "All folds", name, policy)
                ra, rb = v[6]/v[0], v[7]/v[1]
                compare(saved.pop(key), (*v, v[6]+v[7], ra, rb, (ra+rb)/2), f"S7R {key}")
    require(not saved, "S7R unexpected rows")
    def contrast(pair):
        return dict(complete_sets=pair[0], two_indicators=pair[1],
                    difference=pair[0]-pair[1])
    out = {"within_fold_ceiling": contrast([calculated[t, "Abstain"][2] for t in REPORTS])}
    for policy in POLICIES:
        out[policy] = contrast([sum(calculated[t, policy][6:]) for t in REPORTS])
    out["indicator_fallback_matches"] = sum(calculated[REPORTS[0], "Indicators"][6:])
    return out


def reciprocal(rows, blocks, totals):
    """Recover the omitted half by subtraction and exchange training and test roles."""
    halves = index(rows("S7T"), 3, "S7T")
    saved = index(rows("S7S"), 2, "S7S")
    results = defaultdict(list)
    for rep in REPEATS:
        split = {}
        for key, (x, y) in blocks.items():
            f, s, _ = key
            a, b = halves.pop((rep, f, s))
            require(type(a) is int and type(b) is int and 0 <= a <= x and 0 <= b <= y,
                    f"S7T repeat {rep}")
            split[key] = a, b, x-a, y-b
        fold = collapse(split.values(), (f for f, _, _ in split))
        require(all(sum(v[2:])-sum(v[:2]) in (0, 1) for v in fold.values()),
                f"S7T half sizes {rep}")
        for policy in POLICIES:
            data = []
            for projected in (False, True):
                unseen = 0
                matches = [0, 0]
                for (f, _), v in by_report(split, projected).items():
                    for c, t in ((0, 2), (2, 0)):
                        train = v[c:c+2]
                        if not sum(train):
                            unseen += sum(v[t:t+2])
                            if policy == "Abstain":
                                continue
                            train = fold[f][c:c+2]
                        label = int(train[1] > train[0])
                        matches[label] += v[t+label]
                ba = mean(m/n for m, n in zip(matches, totals))
                data.extend((unseen, *matches, sum(matches), ba))
            diff = data[3] - data[8]
            data.extend((diff, int(diff > 0), int(diff == 0), int(diff < 0)))
            compare(saved.pop((policy, rep)), data, f"S7S {policy} repeat {rep}")
            results[policy].append(data)
    out = dict(repeats=len(REPEATS))
    for policy, values in results.items():
        summary = [(mean if i < 11 else sum)(col) for i, col in enumerate(zip(*values))]
        compare(saved.pop((policy, "Summary")), summary, f"S7S {policy} summary")
        out[policy] = dict(mean_complete=summary[3], mean_indicators=summary[8],
                           more_equal_fewer=summary[11:],
                           fewer_CD16_matches=sum(v[2] < v[7] for v in values))
    require(not halves and not saved, "S7S/T unexpected rows")
    return out


def gate(rows, totals):
    selected = {v[4]: v for v in rows("S8E") if v[:4] == ("IFNB", "Fig6", "selected", "pooled")}
    a, b = (selected[k] for k in LABELS)
    for k, v in enumerate((a, b)):
        require(v[5] == totals[k] == sum(v[7:]) and v[6] == v[7+k]
                and v[10] == v[12] == 0, "S8E exact subtype outputs")
    saved = index(rows("S8F"), 4, "S8F")[a[:4]]
    same = sum(x*y for x, y in zip(a[7:], b[7:]))
    n = a[5]*b[5]
    compare(saved[:4], (*totals, n, same), "S8E/F pairs")
    compare(saved[6:8], (n-same, (n-same)/n), "S8E/F separation")
    return dict(observed_matches=a[6]+b[6],
                unrestricted_ceiling=sum(max(pair) for pair in zip(a[7:], b[7:])))


def verify(workbook):
    def rows(key):
        return read_section(workbook, key)[1]

    methods = index(rows("S1A"), 1, "S1A")
    registry = index(rows("S2A"), 1, "S2A")
    require(len(methods) == 27 and len(registry) == 99, "method and registry coverage")
    blocks, pooled = set_counts(rows)
    totals = tuple(map(sum, zip(*blocks.values())))
    return {
        "S1A_S2A": dict(methods=len(methods), registry_entries=len(registry)),
        "S3A_B_C": voting(rows),
        "S4B_F_S5C": populations(rows),
        "S6A_C": naming(rows),
        "S6E": cluster_summary(workbook),
        "S7D_H": objectives(rows),
        "S7F_G_J": permutation(rows, pooled, totals),
        "S7Q_R": leave_one_out(rows, blocks),
        "S7S_T": reciprocal(rows, blocks, totals),
        "S8E_F": gate(rows, totals),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, help="Path to the supplementary workbook")
    args = parser.parse_args()
    try:
        wb = openpyxl.load_workbook(args.workbook, read_only=True, data_only=True)
        try:
            result = verify(wb)
        finally:
            wb.close()
    except (OSError, BadZipFile, InvalidFileException, ValueError, LookupError,
            TypeError, ArithmeticError) as exc:
        parser.error(f"Verification failed ({type(exc).__name__}): {exc}")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
