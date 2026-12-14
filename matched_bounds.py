"""Reconstruct voting limits and joint objectives using staged records.

Each dataset defines its own reference classes. Keep exact output strings,
including JSON encoding of multi-label sets, throughout the comparison.
"""
from collections import Counter, defaultdict
import csv
import gzip
import json

from resolution import ceilings


def unique(rows, fields):
    index = {}
    for row in rows:
        key = tuple(row[x] for x in fields)
        if key in index or any(v in (None, "") for v in key):
            raise ValueError(f"Missing or duplicate record for {fields}")
        index[key] = row
    return index


def bound(records):
    """records contains pairs of output state and reference class."""
    groups = defaultdict(Counter)
    classes = {}
    for state, label in records:
        if state in (None, "") or label in (None, ""):
            raise ValueError("Missing state or reference")
        groups[state][label] += 1
        classes[label] = None
    result = ceilings([[row[c] for c in classes] for row in groups.values()])
    result.update(states=len(groups), classes=len(classes),
                  singletons=sum(sum(row.values()) == 1 for row in groups.values()))
    return result


def voting_limits(records):
    """One dataset only. Every cluster must map to a single vote label."""
    mapping = {}
    for r in records:
        if mapping.setdefault(r["cluster"], r["vote"]) != r["vote"]:
            raise ValueError("Multiple votes in a single cluster")
    clusters = bound((r["cluster"], r["truth"]) for r in records)
    pooled = bound((r["vote"], r["truth"]) for r in records)
    observed = sum(r["vote"] == r["truth"] for r in records)
    raw = sum(r["raw"] == r["truth"] for r in records)
    if not clusters["max_matches"] >= pooled["max_matches"] >= observed:
        raise ValueError("Inconsistent nested limits")
    return dict(clusters=clusters, pooled=pooled, observed=observed, raw=raw)


def read_staged(directory, methods):
    def rows(number):
        source = directory / "figures" / f"fig{number}" / "data" / "cells.csv.gz"
        with gzip.open(source, "rt", encoding="utf-8-sig", newline="") as stream:
            for r in csv.DictReader(stream):
                r["dataset"] = r["dataset"].rsplit("/", 1)[-1]
                yield r

    records = unique(rows(2), ("dataset", "cell_id"))
    states = unique(rows(6), ("dataset", "cell_id", "method"))
    if len(states) != len(records) * len(methods):
        raise ValueError("Mismatched number of records")
    per_dataset = defaultdict(list)
    per_method = defaultdict(list)
    for (ds, cell), r in records.items():
        per_dataset[ds].append(r)
        for method in methods:
            s = states.get((ds, cell, method))
            if not s or s["reference"] != r["truth"] or not s["state_json"]:
                raise ValueError("Mismatched test cells or labels")
            if method == "CellTypist" and json.loads(s["state_json"]) != r["raw"]:
                raise ValueError("CellTypist comparison must use the individual calls")
            per_method[ds, method].append(((s["kind"], s["state_json"]), s["reference"]))
    return ({ds: voting_limits(v) for ds, v in per_dataset.items()},
            {k: bound(v) for k, v in per_method.items()})
