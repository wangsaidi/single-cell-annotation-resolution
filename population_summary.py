"""Audit paired subtype counts and the sensitivity of cluster names to typography.

These are descriptive checks on saved summaries. Neither needs a network call.
"""
import argparse
import csv
import gzip
import io
import json
import re
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path
from zipfile import ZipFile


@contextmanager
def paired_csv(path):
    if path.is_dir():
        source = path / "figures" / "fig3" / "legacy" / "data" / "cells.csv.gz"
        seen, counts = set(), Counter()
        with gzip.open(source, "rt", encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                if r["dataset"] != "IFNB":
                    continue
                if not r["cell_id"] or r["cell_id"] in seen:
                    raise ValueError("IFNB cell IDs must be present and distinct")
                seen.add(r["cell_id"])
                counts[r["truth"], r["scanvi"], r["scsorter"]] += 1
        yield (dict(truth=x, scanvi=y, scsorter=z, cells=n) for (x,y,z), n in counts.items())
    elif path.suffix.lower() == ".zip":
        with ZipFile(path) as z:
            entries = [f for f in z.namelist() if Path(f).name == "B_IFNB_reference_and_paired_calls.csv"]
            if len(entries) != 1:
                raise ValueError("Expected one paired IFNB count table")
            with z.open(entries[0]) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig", newline="") as f:
                yield csv.DictReader(f)
    else:
        with path.open(encoding="utf-8-sig", newline="") as f:
            yield csv.DictReader(f)


def subtype_summary(rows):
    """Each combination of reference and workflow labels occurs once with its frequency."""
    keys = ("truth", "scanvi", "scsorter")
    counts = {k: Counter() for k in keys}
    pairs = Counter()
    seen = set()
    for row in rows:
        labels = tuple(row[k] for k in keys)
        n = int(row["cells"])
        if n < 0 or not all(labels) or labels in seen:
            raise ValueError("Invalid or duplicate paired count")
        seen.add(labels)
        for k, value in zip(keys, labels):
            counts[k][value] += n
        if labels[1] == labels[2] == "CD16 Mono":
            pairs["shared"] += n
        elif labels[1] == "CD16 Mono":
            pairs["scANVI_only"] += n
        elif labels[2] == "CD16 Mono":
            pairs["scSorter_only"] += n
    if not seen:
        raise ValueError("No paired counts")
    result = {}
    for k, c in counts.items():
        total = c["CD14 Mono"] + c["CD16 Mono"]
        result[k] = dict(cd14=c["CD14 Mono"], cd16=c["CD16 Mono"], monocytes=total,
                         cd16_fraction=c["CD16 Mono"] / total if total else None)
    result["cells"] = sum(counts["truth"].values())
    result["cd16_overlap"] = {k: pairs[k] for k in ("shared", "scANVI_only", "scSorter_only")}
    result["net_scSorter_minus_scANVI"] = pairs["scSorter_only"] - pairs["scANVI_only"]
    return result


def canonical(name):
    return " ".join(re.sub(r"^[-*•]\s+", "", name.strip()).casefold().split())


def typography(rows):
    """Compare distinct names only within the same dataset and workflow.

    Normalisation is deterministic and cannot split a group. The partition
    stays fixed exactly when no two distinct original names merge.
    """
    grouped = defaultdict(set)
    for dataset, method, name in rows:
        if not dataset or not method or not isinstance(name, str) or not canonical(name):
            raise ValueError("Expected a dataset, workflow and nonempty parsed name")
        grouped[method, dataset].add(name)
    if not grouped:
        raise ValueError("No names to compare")
    totals = defaultdict(Counter)
    for (method, _), values in grouped.items():
        cleaned = {canonical(name) for name in values}
        totals[method].update(exact=len(values), normalised=len(cleaned),
                              datasets_changed=int(len(values) != len(cleaned)))
    return {k: dict(v) for k, v in totals.items()}


def names_from_workbook(path):
    import openpyxl
    from table_sections import read_section
    w = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        return typography(row[:3] for row in read_section(w, "S6B")[1])
    finally:
        w.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--book", type=Path, help="Annotation workbook for name formatting checks")
    parser.add_argument("--pairs", type=Path, help="Paired IFNB counts CSV, figure source ZIP, or staged directory")
    args = parser.parse_args()
    if not args.book and not args.pairs:
        parser.error("Supply --book and/or --pairs")
    out = {}
    if args.book:
        out["names"] = names_from_workbook(args.book)
    if args.pairs:
        with paired_csv(args.pairs) as data:
            out["subtypes"] = subtype_summary(data)
    print(json.dumps(out, sort_keys=True, indent=2))
