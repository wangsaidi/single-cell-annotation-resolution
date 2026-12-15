"""Rebuild the S1 and S2 plot inputs from the named sections of Table S8.

S1 uses saved scGate calls. Its ARI intervals bound unobserved candidate
identities. S2 uses unsmoothed UCell scores, only as a diagnostic. Nothing
from S2 enters the selection of settings in S1.
"""
import csv
from collections import defaultdict
from io import StringIO
from pathlib import Path
from statistics import mean
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from table_sections import read_section


def _section(wb, code, names):
    """Match the workbook's column order to the plotting script's CSV schema."""
    headers, rows = read_section(wb, code)
    columns = names.split()
    if len(headers) != len(columns):
        raise ValueError(f"Unexpected column count in Table {code}")
    return [dict(zip(columns, row)) for row in rows]


def _archive(path, tables):
    with ZipFile(path, "w") as out:
        for name, rows in tables.items():
            if not rows:
                raise ValueError(f"No records for {name}")
            buf = StringIO(newline="")
            writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
            out.writestr(ZipInfo(name + ".csv"), buf.getvalue(), compress_type=ZIP_DEFLATED)


def _means(grid):
    """Compute unweighted means over training folds within each setting."""
    groups = defaultdict(list)
    for row in grid:
        groups[row["dataset"], row["rule"], row["pos_thr"]].append(row)
    result = []
    for (dataset, rule, threshold), rows in groups.items():
        if len({r["fold"] for r in rows}) != len(rows):
            raise ValueError(f"Duplicated training fold for {dataset}, {rule}, {threshold}")
        ranks = [r["maxRank"] for r in rows]
        f1 = [r["macro_f1"] for r in rows]
        result.append(dict(
            dataset=dataset, rule=rule, pos_thr=threshold, folds=len(rows),
            rank_min=min(ranks), rank_max=max(ranks), macro_f1=mean(f1),
            min_f1=min(f1), max_f1=max(f1),
            unique=mean(r["unique_coverage"] for r in rows),
            correct=mean(r["overall_correct_fraction"] for r in rows),
            multi=mean(r["multi_rate"] for r in rows),
            unassigned=mean(r["unassigned_rate"] for r in rows),
            selected_folds=sum(r["selected"] for r in rows),
        ))
    return result


def _key(row):
    return tuple(row[k] for k in ("dataset", "cohort", "arm", "fold"))


def _index(rows, code):
    result = {_key(r): r for r in rows}
    if len(result) != len(rows):
        raise ValueError(f"Duplicate dataset/cohort/setting/fold in Table {code}")
    return result


def prepare(wb, dest):
    """Write both source archives under dest. Open the workbook with data_only=True."""
    grid = _section(wb, "S8B", """
        dataset fold n_train rule maxRank pos_thr macro_f1 unique_coverage
        overall_correct_fraction multi_cells unassigned_cells multi_rate unassigned_rate selected
    """)
    scores = _section(wb, "S8C", """
        dataset cohort arm fold n types rank_min rank_max threshold unique multi unassigned
        correct wrong unique_coverage correct_fraction accuracy_when_unique macro_f1
    """)
    bounds = _section(wb, "S8D", """
        dataset cohort arm fold n pairs ref_same known_same_output known_joint_same
        multi_ref_same multi_ref_different ari_lower ari_upper ari_lower_fraction
        ari_upper_fraction lower_display upper_display retention_lower retention_upper
        separation_lower separation_upper
    """)
    counts = _section(wb, "S8E", """
        dataset cohort arm fold cell_type n correct CD14_Mono CD16_Mono DC multi unassigned other
    """)
    pairs = _section(wb, "S8F", """
        dataset cohort arm fold CD14_n CD16_n cross_pairs same_output both_empty both_unique
        separated separated_fraction separated_both_unique both_correct
        separated_one_unassigned separated_both_unique_fraction both_correct_fraction
    """)
    diagnostic = _section(wb, "S8G", """
        dataset maxRank effective_min effective_max threshold n all_active unique none multi
        overall_correct ari patterns n_all_active n_unique n_none n_multi n_overall_correct
    """)
    validation = _section(wb, "S8H", """
        dataset fold n_test n_matched scores requested_maxRank effective_cap max_abs_error
        n_mismatch_gt_1e_12 no_cap_max_abs_error no_cap_mismatch_gt_1e_12
    """)

    # Match by keys, never by the row order of the two independent tables.
    by_arm = _index(bounds, "S8D")
    if _index(scores, "S8C").keys() != by_arm.keys():
        raise ValueError("Inconsistent held-out keys in S8C and S8D")
    selected = []
    for row in scores:
        bound = by_arm[_key(row)]
        if row["n"] != bound["n"]:
            raise ValueError(f"Different cohort sizes in S8C and S8D for {_key(row)}")
        if row["arm"] == "selected" and row["fold"] == "pooled":
            selected.append({**row, **bound})

    # S1f uses the matched cohort. Keep its pair counts on both subtype rows.
    by_pair = _index(pairs, "S8F")
    pair_fields = ("cross_pairs", "same_output", "both_empty", "both_unique",
                   "separated", "separated_fraction", "separated_both_unique", "both_correct")
    mono = []
    for row in counts:
        pair = by_pair[_key(row)]
        data = {k.replace("_Mono", " Mono"): v for k, v in row.items()}
        if row["n"] != pair[row["cell_type"].split()[0] + "_n"]:
            raise ValueError(f"Different subtype sizes in S8E and S8F for {_key(row)}")
        data.update({k: pair[k] if row["cohort"] == "Fig6" else None for k in pair_fields})
        mono.append(data)

    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    _archive(dest / "SourceData_FigS1.zip", {
        "training_grid_verified": grid, "training_means": _means(grid),
        "heldout_scores": scores, "native_set_bounds": bounds, "selected_summary": selected,
        "IFNB_monocytes": mono, "IFNB_pair_counts": pairs,
    })
    _archive(dest / "SourceData_FigS2.zip", {
        "rank_check": diagnostic, "rank_validation": validation,
    })
