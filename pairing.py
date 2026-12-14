"""Sensitivity of pairwise ARIs to reporting decisions on fixed archived records.

Usage: python pairing.py --staged STAGED --out RESULTS
       python pairing.py --counts RESULTS/counts.csv --out RECHECK

STAGED is the private directory assembled by stage_archive.py. The first command
uses inputs_2.zip and inputs_6.zip. The second needs only their aggregate pair
counts. Neither command writes cell identifiers. Python 3.10+, standard library.

For a random unordered pair of *distinct* cells, let p and q be the marginal
probabilities of sharing a report under each of two workflows, and r the joint
probability. Then ARI=(r-pq)/((p+q)/2-pq). Since r<=min(p,q), replacing r by
min(p,q) supplies an upper bound determined by the two marginal frequencies.
The bound need not be attainable for a specified collection of block sizes.
Rank is one plus the number of pairings with strictly greater mean ARI.
All means give equal weight to datasets and to constituent pairs. The reported
competitor maximises ARI among all alternative pairings in each comparison.
"""
import argparse
import csv
import gzip
import io
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

GROUPS = {
    "A": ("ACTINN", "CellTypist"),
    "B": ("scANVI", "scSorter"),
    "C": ("AUCell", "scGate"),
    "D": ("AICellType", "GPTCelltype"),
}
METHODS = tuple(m for p in GROUPS.values() for m in p)
EDGES = tuple(combinations(METHODS, 2))
FOCAL = ("CD14 Mono", "CD16 Mono")
ALL, MONO = "All datasets", "IFNB monocytes"
PRIMARY, VOTE, SIZE, CLUSTER, FOCUS = (
    "Individual", "Vote", "Set size", "Cluster ID", "Subtype indicators"
)
COUNT_HEADER = (
    "cohort", "report", "workflow_1", "workflow_2", "cells", "same_1",
    "same_2", "same_both"
)
SUMMARY_HEADER = (
    "cohort", "report", "omitted", "n_datasets", "n_cells", "n_pairings",
    "rank", "mean_ARI", "best_other_ARI", "margin", "bound", "best_other_bound",
    "A", "B", "C", "D", "alternative"
)


def require(test, message):
    if not test:
        raise ValueError(message)


def records(staged, number):
    with ZipFile(staged / "source_data" / f"inputs_{number}.zip") as archive:
        data = archive.read("data/cells.csv.gz")
    stream = io.StringIO(gzip.decompress(data).decode("utf-8-sig"))
    yield from csv.DictReader(stream)


def align(staged):
    """Validate identities in memory only. Retain the archived vote for ties."""
    data = defaultdict(dict)
    raw_by_cluster = defaultdict(Counter)
    votes = {}
    for row in records(staged, 2):
        ds, key = row["dataset"], row["cell_id"]
        require(key not in data[ds], "Duplicate voting record")
        cl = ds, row["cluster"]
        raw_by_cluster[cl][row["raw"]] += 1
        require(votes.setdefault(cl, row["vote"]) == row["vote"], "Inconsistent vote")
        data[ds][key] = {k: row[k] for k in ("truth", "actinn", "raw", "vote")}
    for cl, ct in raw_by_cluster.items():
        require(ct[votes[cl]] == max(ct.values()), "Vote is not a modal class")
    for row in records(staged, 6):
        ds = row["dataset"].split("/")[-1]
        key, method = row["cell_id"], row["method"]
        require(key in data[ds], "Output without matched voting record")
        x = data[ds][key]
        require(x["truth"] == row["reference"], "Conflicting reference labels")
        require(method in GROUPS[row["group"]] and method not in x,
                "Unknown or duplicate method")
        value = json.loads(row["state_json"])
        if method in GROUPS["C"]:
            require(isinstance(value, list) and value == sorted(set(value)),
                    "Candidate lists must be sorted sets")
            value = tuple(value)
        else:
            require(isinstance(value, str), "Single label expected")
        if method in GROUPS["D"]:
            cluster = row["input_cluster"]
            require(cluster and x.setdefault("cluster", cluster) == cluster,
                    "Cluster identity mismatch")
        x[method] = value
    for cases in data.values():
        for x in cases.values():
            require(all(m in x for m in METHODS), "Incomplete matched outputs")
            require(x["raw"] == x["CellTypist"] and x["actinn"] == x["ACTINN"],
                    "Class predictions disagree across archives")
    return data


def output(record, method, report):
    if report == VOTE and method == "CellTypist":
        return record["vote"]
    if method in GROUPS["C"]:
        if report == SIZE:
            return len(record[method])
        if report == FOCUS:
            return tuple(label in record[method] for label in FOCAL)
    if report == CLUSTER and method in GROUPS["D"]:
        return record["cluster"]
    return record[method]


def same(values):
    return sum(comb(n, 2) for n in Counter(values).values())


def pair_counts(cells, report):
    vals = {m: [output(r, m, report) for r in cells] for m in METHODS}
    marginal = {m: same(v) for m, v in vals.items()}
    return {(i, j): (len(cells), marginal[i], marginal[j], same(zip(vals[i], vals[j])))
            for i, j in EDGES}


def aggregate(staged):
    cases = align(staged)
    ifnb = [r for r in cases["IFNB"].values() if r["truth"] in FOCAL]
    require({r["truth"] for r in ifnb} == set(FOCAL), "Missing focal type")
    for ds in sorted(cases) + [MONO]:
        rows = ifnb if ds == MONO else list(cases[ds].values())
        primary = pair_counts(rows, PRIMARY)
        for edge, counts in primary.items():
            yield (ds, PRIMARY, *edge, *counts)
        # A concise delta table. Unchanged dyads reuse the original counts.
        reports = (FOCUS,) if ds == MONO else (VOTE, SIZE, CLUSTER)
        for report in reports:
            for edge, counts in pair_counts(rows, report).items():
                if counts != primary[edge]:
                    yield (ds, report, *edge, *counts)


def scores(n, i, j, both):
    total = comb(n, 2)
    require(n > 1 and max(0, i+j-total) <= both <= min(i, j),
            "Inconsistent pair marginals")
    denom = (i+j)*total - 2*i*j
    require(denom > 0, "Both reports degenerate, ARI convention required")
    observed = Fraction(2*(both*total-i*j), denom)
    bound = Fraction(2*(min(i,j)*total-i*j), denom)
    return observed, bound


def pairings(methods):
    if not methods:
        yield ()
    else:
        for idx in range(1, len(methods)):
            edge = methods[0], methods[idx]
            rest = methods[1:idx] + methods[idx+1:]
            for matching in pairings(rest):
                yield (edge,) + matching



def summary(rows):
    sizes = {}
    table = defaultdict(dict)
    for ds, rep, u, v, n, i, j, both in rows:
        n = int(n)
        require(sizes.setdefault(ds, n) == n, "Mismatched sample sizes")
        x = table[ds, rep]
        require((u, v) in EDGES and (u, v) not in x, "Invalid or duplicate pair")
        x[u, v] = scores(n, int(i), int(j), int(both))
    datasets = sorted(set(sizes) - {MONO})
    for ds in sizes:
        require(set(table[ds, PRIMARY]) == set(EDGES), "Incomplete primary table")

    def one(cohort, rep, omitted="None"):
        ds = datasets if cohort == ALL else [cohort]
        use = [m for g, pair in GROUPS.items() if g != omitted for m in pair]
        values = [table[d, PRIMARY] | table[d, rep] for d in ds]
        avg = {edge: tuple(mean(x[edge][k] for x in values) for k in (0, 1))
               for edge in combinations(use, 2)}
        combos = list(pairings(use))
        scores_by_pair = {p: tuple(mean(avg[e][k] for e in p) for k in (0, 1))
                          for p in combos}
        top = max(combos[1:], key=lambda p: scores_by_pair[p][0])
        a, b = scores_by_pair[combos[0]]
        c, d = scores_by_pair[top]
        rank = 1 + sum(z[0] > a for z in scores_by_pair.values())
        labels = " | ".join(i + " + " + j for i, j in top)
        per_group = [float(avg[e][0]) if g != omitted else ""
                     for g, e in GROUPS.items()]
        return (cohort, rep, omitted, len(ds), sum(sizes[k] for k in ds),
                len(combos), rank, *map(float, (a, c, a-c, b, d)),
                *per_group, labels)

    yield one(ALL, PRIMARY)
    for group in GROUPS:
        yield one(ALL, PRIMARY, group)
    for rep in (VOTE, SIZE, CLUSTER):
        yield one(ALL, rep)
    for rep in (PRIMARY, FOCUS):
        yield one(MONO, rep)
    for ds in datasets:
        for rep in (PRIMARY, VOTE):
            yield one(ds, rep)


def write(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream).writerows([fields, *rows])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--staged", type=Path)
    source.add_argument("--counts", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.staged:
        rows = list(aggregate(args.staged))
        write(args.out / "counts.csv", COUNT_HEADER, rows)
    else:
        with args.counts.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream)
            require(tuple(next(reader)) == COUNT_HEADER, "Invalid count columns")
            rows = list(reader)
    write(args.out / "pairing.csv", SUMMARY_HEADER, list(summary(rows)))


if __name__ == "__main__":
    main()
