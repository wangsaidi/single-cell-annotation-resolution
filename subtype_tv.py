"""Total variation between two conditional output distributions.

Run on staged classification records. Labels may be reused freely across
output states. The equality tested here does not assume that a name is valid.
"""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from resolution import ceilings


def binary_limits(counts):
    """Rows index observed outputs, columns index two present reference types."""
    rows = [tuple(r) for r in counts]
    if not rows or any(len(row) != 2 for row in rows):
        raise ValueError("Exactly two columns are required")
    result = ceilings(rows)
    left, right = map(sum, zip(*rows))
    tv = sum(abs(Fraction(x, left) - Fraction(y, right)) for x, y in rows) / 2
    if (1 + tv) / 2 != result["balanced_accuracy"]:
        raise ArithmeticError("Conditional distributions and the block solution disagree")
    return dict(cells=result["cells"], states=len(rows), max_matches=result["max_matches"],
                total_variation=tv, balanced_accuracy=result["balanced_accuracy"])


def compare(records, dataset, first, second):
    if first == second:
        raise ValueError("Choose distinct reference types")
    classes = (first, second)
    data = defaultdict(lambda: defaultdict(Counter))
    seen = defaultdict(dict)
    for r in records:
        if r["dataset"].rsplit("/", 1)[-1] != dataset or r["reference"] not in classes:
            continue
        method, cell, label = r["method"], r["cell_id"], r["reference"]
        if not method or not cell or cell in seen[method] or not r["state_json"]:
            raise ValueError("Non-unique or incomplete annotation record")
        seen[method][cell] = label
        data[method][r["kind"], r["state_json"]][label] += 1
    if not seen or any(cells != next(iter(seen.values())) for cells in seen.values()):
        raise ValueError("No common labelled sample")
    return {m: binary_limits([[c[first], c[second]] for c in groups.values()])
            for m, groups in data.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("staged", type=Path, help="Local directory prepared by stage_archive.py")
    parser.add_argument("--dataset", default="IFNB")
    parser.add_argument("--types", nargs=2, default=("CD14 Mono", "CD16 Mono"))
    args = parser.parse_args()
    path = args.staged / "figures" / "fig6" / "data" / "cells.csv.gz"
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        print(json.dumps(compare(csv.DictReader(f), args.dataset, *args.types),
                         indent=2, default=str, sort_keys=True))
