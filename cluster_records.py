"""Validate paired cluster names and ordered markers in the workbook (Table S6E)."""
from collections import Counter, defaultdict
from pathlib import PurePosixPath

from table_sections import read_section


COLUMNS = (
    "dataset_id", "cluster", "n_cells", "AICellType", "GPTCelltype",
    "AICellType_clusters_per_name", "GPTCelltype_clusters_per_name",
    "aic_marker_genes", "gpt_marker_genes", "ordered_markers_equal",
    "marker_sets_equal", "shared_top10",
)


def require(ok, reason):
    if not ok:
        raise ValueError("Table S6E: " + reason)


def flag(value):
    """Excel may store these as logical values or as the text True/False."""
    if isinstance(value, bool):
        return value
    if isinstance(value, str) and value.lower() in ("false", "true"):
        return value.lower() == "true"
    raise ValueError(f"Table S6E: invalid equality flag {value!r}")


def parse_records(headers, rows):
    require(tuple(headers) == COLUMNS, "check field names and column order")
    records = []
    ids = set()
    for row in rows:
        require(len(row) == len(COLUMNS), "incomplete record")
        r = dict(zip(COLUMNS, row))
        cluster = r["cluster"]
        require(isinstance(cluster, (str, int)) and not isinstance(cluster, bool)
                and str(cluster).strip(), "missing or invalid cluster ID")
        r["cluster"] = str(cluster)
        key = (r["dataset_id"], r["cluster"])
        require(key not in ids, f"duplicate cluster {key}")
        ids.add(key)
        for col in (0, 3, 4, 7, 8):
            value = row[col]
            require(isinstance(value, str) and value.strip(), f"invalid {COLUMNS[col]} in {key}")
        for col in (2, 5, 6, 11):
            value = row[col]
            require(type(value) is int and value >= (0 if col == 11 else 1),
                    f"invalid {COLUMNS[col]} in {key}")
        left, right = (row[i].split("|") for i in (7, 8))
        for genes in (left, right):
            require(len(genes) == len(set(genes)) == 10 and all(genes),
                    f"expected ten distinct markers per list in {key}")
        same = r["ordered_markers_equal"] = flag(row[9])
        equal = r["marker_sets_equal"] = flag(row[10])
        require(same == (left == right) and equal == (set(left) == set(right))
                and row[11] == len(set(left) & set(right)), f"marker comparison in {key}")
        records.append(r)
    return records


def dataset_names(book):
    """Use registry IDs, which remain unambiguous even if two cohorts have equal size."""
    return {ds: PurePosixPath(path).name for ds, path, *_ in read_section(book, "S2A")[1]}


def paired_records(book):
    records = parse_records(*read_section(book, "S6E"))
    registry = {ds: n for ds, _, n, *_ in read_section(book, "S2A")[1]}
    names = dataset_names(book)
    groups = defaultdict(list)
    for r in records:
        groups[r["dataset_id"]].append(r)
    cohorts = {row[0]: row for row in read_section(book, "S6C")[1] if row[1] == "Yes"}
    require(len(groups) == len(cohorts) and {names.get(ds) for ds in groups} == set(cohorts),
            "dataset IDs disagree with S2A or S6C")
    counts = {}
    for ds, rows in groups.items():
        dataset = names[ds]
        n = sum(r["n_cells"] for r in rows)
        info = cohorts[dataset]
        require(n == registry[ds] == info[2], f"cell totals in S2A/S6C for {ds}")
        same = sum(r["ordered_markers_equal"] for r in rows)
        equal = sum(r["marker_sets_equal"] for r in rows)
        require((len(rows), same, equal) == tuple(info[4:7]), f"marker totals in S6C for {ds}")
        for method in ("AICellType", "GPTCelltype"):
            # Punctuation and trailing spaces are part of the reported name.
            freq = Counter(r[method] for r in rows)
            cells = Counter()
            for r in rows:
                name = r[method]
                require(freq[name] == r[method + "_clusters_per_name"],
                        f"name multiplicity for {ds}, {method}")
                cells[name] += r["n_cells"]
            for name in freq:
                counts[dataset, method, name] = (cells[name], freq[name])
    pooled = read_section(book, "S6B")[1]
    require(len(pooled) == len(counts) and
            {tuple(row[:3]): tuple(row[3:5]) for row in pooled} == counts,
            "exact names, cell totals or cluster counts disagree with S6B")
    ifnb = {r["cluster"]: r["n_cells"] for r in records if names[r["dataset_id"]] == "IFNB"}
    for cluster, cd14, cd16, other in read_section(book, "S6D")[1]:
        require(ifnb.get(str(cluster)) == cd14 + cd16 + other, f"IFNB cluster {cluster} in S6D")
    return records


def summary(book):
    records = paired_records(book)
    ordered = sum(r["ordered_markers_equal"] for r in records)
    equal = sum(r["marker_sets_equal"] for r in records)
    return dict(datasets=len({r["dataset_id"] for r in records}), clusters=len(records),
                cells=sum(r["n_cells"] for r in records), same_order=ordered,
                reordered=equal-ordered, different_sets=len(records)-equal)
