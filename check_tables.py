"""Read cached aggregate tables locally and check key calculations."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import isclose
from pathlib import Path
from statistics import mean

from resolution import ceilings, collapse
from table_sections import read_section
from cluster_records import summary as cluster_summary
from matched_bounds import read_staged, unique


def require(value, context):
    if not value:
        raise ValueError(f"Inconsistent or missing table entries in {context}")


def close(x, y):
    return isclose(x, y, rel_tol=1e-9, abs_tol=1e-9)


def check_limits(workbook, voting, methods, staged):
    """Compare cached aggregates. Optionally reconstruct counts from cell records."""
    modern = "Table_S3A" in workbook.defined_names
    tab = read_section(workbook, "S7D")[1]
    indexed = unique(tab, (0, 1))
    require(set(indexed) == {(row[0], m) for row in voting for m in methods}, "S7D keys")
    if modern:
        pooling = {r[0]: (*r[:3], *r[24:30], r[16], *r[30:]) for r in voting}
        objectives = {(r[0], r[1]): (*r[:2], r[12], *r[2:5], r[13], r[11],
                                     *r[8:10], *r[14:]) for r in tab}
    elif "S41_VotePooling" in workbook.sheetnames:
        pooling = {k[0]: v for k, v in unique(
            workbook["S41_VotePooling"].iter_rows(min_row=5, values_only=True), (0,)).items()}
        objectives = unique(workbook["S38_Objectives"].iter_rows(min_row=5, values_only=True), (0, 1))
    else:
        # The original 36-table layout predates both supplementary decompositions.
        pooling = objectives = None
    if pooling is not None:
        require(set(pooling) == {r[0] for r in voting} and set(objectives) == set(indexed),
                "S3A and S7D keys")
    if staged is not None:
        votes, bounds = read_staged(staged, methods)
        require(set(bounds) == set(indexed), "staged workflow keys")
    errors = 0
    for r in voting:
        ds, n, clusters = r[:3]
        optimum = n - r[5]
        observed = optimum - r[6]
        if pooling is not None:
            p = pooling[ds]
            require(len(p) == 12 and p[:3] == r[:3] and 0 < p[3] <= clusters
                    and p[4] == optimum >= p[5] >= observed == p[6]
                    and p[7] == optimum - p[5] and p[8] == p[5] - observed
                    and close(p[9], r[16]) and close(100 * (p[9] - p[10]), p[11])
                    and p[11] >= 0, "S3A vote pooling")
            errors += n - p[5]
        if staged is not None:
            z = votes[ds]
            c, u = z["clusters"], z["pooled"]
            require(c["states"] == clusters and c["cells"] == n and c["max_matches"] == optimum
                    and z["observed"] == observed and close(z["raw"]/n, r[10])
                    and close(c["balanced_accuracy"], r[16])
                    and close(c["max_ba_at_max_accuracy"], r[17]), "staged cluster bounds")
            if pooling is not None:
                require(u["states"] == p[3] and u["max_matches"] == p[5]
                        and close(u["balanced_accuracy"], p[10]), "staged vote bounds")
            else:
                errors += u["min_errors"]
    conflicts = 0
    for key, r in indexed.items():
        n, k, states, singletons, hits, missed, acc, ba, exact, joint = r[2:12]
        require(hits + missed == n and close(hits/n, acc)
                and close(Fraction(exact), ba) and joint in (0, 1), "S7D ceilings")
        conflicts += int(not joint)
        if objectives is not None:
            o = objectives[key]
            bad, flag, a, b, b_at_a, a_at_b, b_loss, a_loss = o[6:]
            require(o[3:6] == r[2:5] and flag == (joint if modern else "yes" if joint else "no")
                    and 0 <= bad <= states and close(acc, a) and close(ba, b)
                    and (bad == 0) == bool(joint) == (b_loss == 0) == (a_loss == 0)
                    and min(a_loss, b_loss) >= 0 and close(100 * (a - a_at_b), a_loss)
                    and close(100 * (b - b_at_a), b_loss), "S7D objective trade-offs")
        if staged is not None:
            z = bounds[key]
            require((z["cells"], z["classes"], z["states"], z["singletons"],
                     z["max_matches"], z["balanced_accuracy"], z["joint_optimum"]) ==
                    (n, k, states, singletons, hits, Fraction(exact), bool(joint)), "staged objectives")
            if objectives is not None:
                require(z["incompatible_states"] == bad and close(z["ba_loss_pp"], b_loss)
                        and close(z["accuracy_loss_pp"], a_loss), "staged objective losses")
    summary = {"workflow_dataset_pairs": len(indexed), "incompatible_objectives": conflicts}
    if pooling is not None or staged is not None:
        summary["minimum_errors_by_vote_label"] = errors
    return summary


def audit(workbook, staged=None):
    def rows(name):
        result = read_section(workbook, name)[1]
        require(result and all(row[0] is not None for row in result), name)
        return result

    output = {}
    if "Table_S6E" in workbook.defined_names:
        output["S6E"] = cluster_summary(workbook)
    # One label per fixed cluster. Observed voting errors and minimum errors differ.
    vote = defaultdict(Counter)
    for r in unique(rows("S3C"), (0, 1)).values():
        dataset, _, n, _, modal, _, correct, voted, rescued, lost = r[:10]
        require(correct + rescued - lost == voted <= modal <= n, "S3C")
        vote[dataset].update(cells=n, raw_errors=n-correct, voted_errors=n-voted,
                             minimum_errors=n-modal, excess_errors=modal-voted)
    voting = rows("S3A")
    require({k[0] for k in unique(voting, (0,))} == set(vote), "S3A/S3C")
    for r in voting:
        g = vote[r[0]]
        require((r[1], r[5], r[6]) == (g["cells"], g["minimum_errors"], g["excess_errors"]), "S3A")
        require(close(1 - g["raw_errors"]/g["cells"], r[10])
                and close(1 - g["voted_errors"]/g["cells"], r[13]), "S3A accuracy")
        if len(r) > 18:
            require((r[18], r[19], r[20], r[21]) ==
                    (g["raw_errors"], g["voted_errors"], r[5] - r[18], r[19] - r[18])
                    and close(100 * r[20]/r[1], r[22]) and close(100 * r[21]/r[1], r[23]),
                    "S3A decomposition")
    output["cluster_voting"] = dict(sum(vote.values(), Counter()))

    # Pool equal names within each dataset only. Keep whitespace and punctuation.
    named = defaultdict(Counter)
    seen = set()
    for r in rows("S6B"):
        ds, method, name, cells, clusters, _, pooled, original, lost = r
        require((ds, method, name) not in seen and original - pooled == lost >= 0, "S6B")
        seen.add((ds, method, name))
        named[ds, method].update(n=cells, groups=clusters, original=original, pooled=pooled)
    totals = defaultdict(Counter)
    name_bounds = rows("S6A")
    require(len(named) == len(name_bounds), "S6A/S6B")
    for r in name_bounds:
        g = named[r[0], r[1]]
        require([r[2], r[3], r[6], r[7]] == [g[k] for k in ("n", "groups", "original", "pooled")], "S6A")
        totals[r[1]].update(g)
    output["name_ceilings"] = {
        method: {"cluster": t["original"]/t["n"], "name": t["pooled"]/t["n"]}
        for method, t in totals.items()
    }

    # Equal weight per workflow outside the focal mathematical group.
    pairs = (("ACTINN", "CellTypist"), ("scANVI", "scSorter"),
             ("AUCell", "scGate"), ("AICellType", "GPTCelltype"))
    partner = {m: p for a, b in pairs for m, p in ((a, b), (b, a))}
    output["conditional_limits"] = check_limits(workbook, voting, partner, staged)
    ari = defaultdict(dict)
    for ds, a, b, score, _ in rows("S7A"):
        require(a != b and a in partner and b in partner and (a, b) not in ari[ds], "S7A")
        ari[ds][a, b] = ari[ds][b, a] = score
    contrasts = Counter()
    for mat in ari.values():
        for m, p in partner.items():
            delta = mat[m, p] - mean(mat[m, t] for t in partner if t not in {m, p})
            sign = "tie" if abs(delta) < 1e-10 else ("higher" if delta > 0 else "lower")
            contrasts[sign] += 1
    output["within_group_vs_cross_group_ARI"] = dict(contrasts)

    for r in rows("S7B"):
        _, _, ref_ari, states, kept, same, merged, different, retention, separation = r
        require(isclose(kept/same, retention, abs_tol=1e-10), "S7B retention")
        require(isclose(1-merged/different, separation, abs_tol=1e-10), "S7B separation")
        total = same + different
        expected = Fraction(same * (kept + merged), total)
        denominator = Fraction(same + kept + merged, 2) - expected
        if denominator:
            require(isclose(float((kept-expected)/denominator), ref_ari, abs_tol=1e-10), "S7B ARI")
        require(states != 1 or (merged == different and kept == same), "S7B constant")
    for r in rows("S7C"):
        require(r[2]*r[3] == r[5] == r[6]+r[7] and isclose(r[7]/r[5], r[8], abs_tol=1e-10), "S7C")

    # Candidate sets in known monocytes. The allowed set is constant within a projection.
    labels = ["CD14 Mono", "CD16 Mono"]
    matrix, keys, seen_sets = [], [], set()
    for complete, focal, n1, n2, free, restricted in rows("S7F"):
        active = frozenset(json.loads(complete))
        allowed = tuple(i for i, label in enumerate(labels) if label in active)
        require(active not in seen_sets and set(json.loads(focal)) == active.intersection(labels), "S7F labels")
        seen_sets.add(active)
        row = [n1, n2]
        require(max(row) == free and max((row[i] for i in allowed), default=0) == restricted, "S7F counts")
        matrix.append(row)
        keys.append(allowed)
    projected = collapse(matrix, keys)
    results = [ceilings(matrix), ceilings(projected.values()),
               ceilings(matrix, keys), ceilings(projected.values(), projected.keys())]
    projection = rows("S7G")
    values = [r["max_matches"] for r in results]
    require(values == [sum(r[i] for r in projection) for i in range(4, 8)], "S7G")
    output["AUCell_max_matches"] = dict(zip(
        ["full_free", "projected_free", "full_restricted", "projected_restricted"], values))
    for r in rows("S4D"):
        reference, calls, overlap = r[4:7]
        require(r[7:11] == (calls-overlap, reference-overlap, calls-reference,
                            reference+calls-2*overlap), "S4D")
    for r in rows("S4E"):
        require(isclose(r[2]/r[1], r[3], abs_tol=1e-9), "S4E")
    return output


if __name__ == "__main__":
    import openpyxl

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("--staged", type=Path, help="Private directory made by stage_archive.py")
    args = parser.parse_args()
    wb = openpyxl.load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        print(json.dumps(audit(wb, args.staged), indent=2, sort_keys=True))
    finally:
        wb.close()
