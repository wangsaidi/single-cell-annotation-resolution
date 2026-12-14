"""Read displayed workbook sections from the saved formula caches (read-only).

Table_S3A, for example, is a workbook-scoped Excel name referring to the
heading row and its records. Sheet positions, row numbers and widths may vary.
Older workbooks store each section in a separate worksheet.
"""
from openpyxl.utils.cell import range_boundaries


LEGACY = {
    "S3A": "S11_Voting", "S3B": "S12_VoteClasses", "S3C": "S13_Clusters",
    "S4A": "S4_Reference", "S4B": "S5_Categories", "S4C": "S6_Omissions",
    "S4D": "S27_Membership", "S4E": "S28_Ins2",
    "S5A": "S7_Decisions", "S5B": "S8_ActiveSets", "S5C": "S9_MarkerClasses",
    "S6A": "S14_NameBounds", "S6B": "S15_NameGroups", "S6C": "S16_TextInputs", "S6D": "S17_IFNB",
    "S7A": "S20_PairARI", "S7B": "S21_ReferencePairs", "S7C": "S22_IFNBpairs",
    "S7D": "S23_PartitionBounds", "S7F": "S25_AUCellSets",
    "S7G": "S26_AUCellProjection",
}


def read_section(wb, section):
    """Return the headers and records, preserving the original types and order."""
    key = "Table_" + section
    named = wb.defined_names.get(key)
    if named is not None:
        bounds = list(named.destinations)
        if len(bounds) != 1:
            raise ValueError(f"{key} must refer to one contiguous rectangle")
        tab, address = bounds[0]
        x0, y0, x1, y1 = range_boundaries(address)
        block = wb[tab].iter_rows(min_row=y0, max_row=y1, min_col=x0,
                                  max_col=x1, values_only=True)
    elif LEGACY.get(section) in wb.sheetnames:
        block = wb[LEGACY[section]].iter_rows(min_row=4, values_only=True)
    else:
        raise ValueError(f"Missing workbook-defined range {key}")
    headings, *records = block
    if (not records or any(h is None for h in headings)
            or len(set(headings)) != len(headings)
            or any(row[0] is None for row in records)):
        raise ValueError(f"Check the column headings and records in {key}")
    return headings, records
