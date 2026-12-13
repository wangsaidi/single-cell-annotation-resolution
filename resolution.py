"""Exact reference-agreement ceilings for grouped annotation outputs.

Each row is one retained output, each column a reference category.
Rows may be assigned independently. A restricted rule can force abstention.
Assignment uses the evaluation counts retrospectively and is not a predictor.
"""
from fractions import Fraction


def ceilings(counts, allowed=None):
    """Return maximum matches and exact accuracy and balanced-accuracy ceilings.

    counts is a nonempty sequence of rows of nonnegative integer counts.
    allowed, if specified, lists permitted zero-based column indices per row.
    An empty set forces abstention and contributes zero to either objective.
    Balanced accuracy includes every reference class and weights them equally.
    """
    rows = [tuple(row) for row in counts]
    if not rows or not rows[0]:
        raise ValueError("Provide a non-empty counts matrix")
    k = len(rows[0])
    if any(len(row) != k or any(type(n) is not int or n < 0 for n in row) for row in rows):
        raise ValueError("Rows must have the same width and nonnegative integer counts")
    if any(sum(row) == 0 for row in rows):
        raise ValueError("Discard unused output states before computing ceilings")
    totals = list(map(sum, zip(*rows)))
    if 0 in totals:
        raise ValueError("Choose only classes represented in the reference")
    if allowed is None:
        allowed = [range(k)] * len(rows)
    matches = 0
    balanced = Fraction()
    joint = True
    for row, labels in zip(rows, allowed, strict=True):
        options = set(labels)
        if not options:
            continue
        if any(type(i) is not int or not 0 <= i < k for i in options):
            raise ValueError("An allowed index is outside the reference vocabulary")
        weighted = {i: Fraction(row[i], k * totals[i]) for i in options}
        best = max(row[i] for i in options)
        best_weighted = max(weighted.values())
        joint &= any(row[i] == best and weighted[i] == best_weighted for i in options)
        matches += best
        balanced += best_weighted
    return {
        "cells": sum(totals),
        "max_matches": matches,
        "min_errors": sum(totals) - matches,
        "accuracy": Fraction(matches, sum(totals)),
        "balanced_accuracy": balanced,
        "joint_optimum": joint,
    }


def collapse(counts, groups):
    """Pool rows by a retained grouping key, keeping first appearance order."""
    pooled = {}
    for row, key in zip(counts, groups, strict=True):
        total = pooled.setdefault(key, [0] * len(row))
        pooled[key] = [a + b for a, b in zip(total, row, strict=True)]
    return pooled


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="JSON object with counts and optional allowed")
    args = parser.parse_args()
    obj = json.loads(args.input.read_text(encoding="utf-8"))
    print(json.dumps(ceilings(**obj), default=str, indent=2))
