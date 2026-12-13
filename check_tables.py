"""Read cached aggregate tables locally and check key calculations."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import isclose
from pathlib import Path
from statistics import mean

from resolution import ceilings, collapse


def require(value, context):
    if not value:
        raise ValueError(f"Inconsistent or missing table entries in {context}")


def audit(workbook):
    def rows(name):
        result = list(workbook[name].iter_rows(min_row=5, values_only=True))
        require(result and all(row[0] is not None for row in result), name)
        return result

    output = {}
    # One label per fixed cluster. Observed voting errors and minimum errors differ.
    vote = defaultdict(Counter)
    for r in rows("S13_Clusters"):
        dataset, _, n, _, modal, _, correct, voted, rescued, lost = r[:10]
        require(correct + rescued - lost == voted <= modal <= n, "S13")
        vote[dataset].update(cells=n, raw_errors=n-correct, voted_errors=n-voted,
                             minimum_errors=n-modal, excess_errors=modal-voted)
    voting = rows("S11_Voting")
    require(len(vote) == len(voting), "S11/S13")
    for r in voting:
        g = vote[r[0]]
        require((r[1], r[5], r[6]) == (g["cells"], g["minimum_errors"], g["excess_errors"]), "S11")
    output["cluster_voting"] = dict(sum(vote.values(), Counter()))

    # Pool equal names within each dataset only. Keep whitespace and punctuation.
    named = defaultdict(Counter)
    seen = set()
    for r in rows("S15_NameGroups"):
        ds, method, name, cells, clusters, _, pooled, original, lost = r
        require((ds, method, name) not in seen and original - pooled == lost >= 0, "S15")
        seen.add((ds, method, name))
        named[ds, method].update(n=cells, groups=clusters, original=original, pooled=pooled)
    totals = defaultdict(Counter)
    name_bounds = rows("S14_NameBounds")
    require(len(named) == len(name_bounds), "S14/S15")
    for r in name_bounds:
        g = named[r[0], r[1]]
        require([r[2], r[3], r[6], r[7]] == [g[k] for k in ("n", "groups", "original", "pooled")], "S14")
        totals[r[1]].update(g)
    output["name_ceilings"] = {
        method: {"cluster": t["original"]/t["n"], "name": t["pooled"]/t["n"]}
        for method, t in totals.items()
    }

    # Equal weight per workflow outside the focal mathematical group.
    pairs = (("ACTINN", "CellTypist"), ("scANVI", "scSorter"),
             ("AUCell", "scGate"), ("AICellType", "GPTCelltype"))
    partner = {m: p for a, b in pairs for m, p in ((a, b), (b, a))}
    ari = defaultdict(dict)
    for ds, a, b, score, _ in rows("S20_PairARI"):
        require(a != b and a in partner and b in partner and (a, b) not in ari[ds], "S20")
        ari[ds][a, b] = ari[ds][b, a] = score
    contrasts = Counter()
    for mat in ari.values():
        for m, p in partner.items():
            delta = mat[m, p] - mean(mat[m, t] for t in partner if t not in {m, p})
            sign = "tie" if abs(delta) < 1e-10 else ("higher" if delta > 0 else "lower")
            contrasts[sign] += 1
    output["within_group_vs_cross_group_ARI"] = dict(contrasts)

    for r in rows("S21_ReferencePairs"):
        _, _, ref_ari, states, kept, same, merged, different, retention, separation = r
        require(isclose(kept/same, retention, abs_tol=1e-10), "S21 retention")
        require(isclose(1-merged/different, separation, abs_tol=1e-10), "S21 separation")
        total = same + different
        expected = Fraction(same * (kept + merged), total)
        denominator = Fraction(same + kept + merged, 2) - expected
        if denominator:
            require(isclose(float((kept-expected)/denominator), ref_ari, abs_tol=1e-10), "S21 ARI")
        require(states != 1 or (merged == different and kept == same), "S21 constant")
    for r in rows("S22_IFNBpairs"):
        require(r[2]*r[3] == r[5] == r[6]+r[7] and isclose(r[7]/r[5], r[8], abs_tol=1e-10), "S22")

    # Candidate sets in known monocytes. The allowed set is constant within a projection.
    labels = ["CD14 Mono", "CD16 Mono"]
    matrix, keys, seen_sets = [], [], set()
    for complete, focal, n1, n2, free, restricted in rows("S25_AUCellSets"):
        active = frozenset(json.loads(complete))
        allowed = tuple(i for i, label in enumerate(labels) if label in active)
        require(active not in seen_sets and set(json.loads(focal)) == active.intersection(labels), "S25 labels")
        seen_sets.add(active)
        row = [n1, n2]
        require(max(row) == free and max((row[i] for i in allowed), default=0) == restricted, "S25 counts")
        matrix.append(row)
        keys.append(allowed)
    projected = collapse(matrix, keys)
    results = [ceilings(matrix), ceilings(projected.values()),
               ceilings(matrix, keys), ceilings(projected.values(), projected.keys())]
    projection = rows("S26_AUCellProjection")
    values = [r["max_matches"] for r in results]
    require(values == [sum(r[i] for r in projection) for i in range(4, 8)], "S26")
    output["AUCell_max_matches"] = dict(zip(
        ["full_free", "projected_free", "full_restricted", "projected_restricted"], values))
    for r in rows("S27_Membership"):
        reference, calls, overlap = r[4:7]
        require(r[7:11] == (calls-overlap, reference-overlap, calls-reference,
                            reference+calls-2*overlap), "S27")
    for r in rows("S28_Ins2"):
        require(isclose(r[2]/r[1], r[3], abs_tol=1e-9), "S28")
    return output


if __name__ == "__main__":
    import openpyxl

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    args = parser.parse_args()
    wb = openpyxl.load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        print(json.dumps(audit(wb), indent=2, sort_keys=True))
    finally:
        wb.close()
