"""Count joint outcomes on matched IFNB cells. No text-to-subtype mapping is used."""

from collections import Counter
from itertools import pairwise


import numpy as np
import pandas as pd

from data import METHODS, ROOT

SUBTYPES = ("CD14 Mono", "CD16 Mono")
HERE = ROOT/"source_data"
FLOW_ORDER = (5, 0, 1, 2, 4, 3, 6, 7)
NAMES = {
    "Monocytes": "Mono",
    "Non-classical Monocytes": "NC",
    "Dendritic Cells": "DC",
    "Plasmacytoid Dendritic Cells": "pDC",
}


def display_state(method, state):
    if method < 4:
        return {"CD14 Mono":"14", "CD16 Mono":"16"}.get(state, "Other")
    if method < 6:
        present = tuple(label in state for label in SUBTYPES)
        return {(True, False):"14", (False, True):"16",
                (True, True):"Both", (False, False):"Neither"}[present]
    return NAMES[state.rstrip()]


def native_matrices(wide):
    # The flags compare two cells *within* one workflow. Each row of flags
    # is an identical cross-subtype pair for all eight workflows.
    codes = wide.apply(lambda column: pd.factorize(column, sort=False)[0]).to_numpy()
    index = wide.index.get_level_values("reference")
    cd14, cd16 = (codes[index == sub] for sub in SUBTYPES)
    same = (cd14[:, None, :] == cd16[None, :, :]).reshape(-1, 8).astype(np.int64)
    n = len(same)
    assert n == 199045
    row_same = same.sum(axis=0)
    both_same = same.T @ same
    row_only = row_same[:, None] - both_same
    assert row_same.tolist()==[5569,8455,4599,109135,9886,199045,4015,198810]
    assert np.array_equal(both_same, both_same.T)
    assert np.array_equal(np.diag(both_same), row_same)
    assert both_same[2,6] == 56 and row_only[2,6] == 4543 and row_only[6,2] == 3959
    records = []
    for i, first in enumerate(METHODS):
        for j, second in enumerate(METHODS):
            if i != j:
                records.append((first, second, n, row_same[i], row_only[i,j], both_same[i,j],
                                100*row_only[i,j]/n, 100*both_same[i,j]/row_same[i]))
    table = pd.DataFrame(records, columns=["row","column","cross_pairs","same_in_row",
        "same_in_row_only","same_in_both","d1_pct_of_all","d2_pct_given_same_in_row"])
    table.to_csv(HERE/"D_matrices.csv",index=False)
    return row_only/n, both_same/row_same[:, None], row_same


def flow_tables(wide):
    records, cohorts = [], []
    for reference in SUBTYPES:
        block = wide.xs(reference, level="reference")
        display = pd.DataFrame({METHODS[i]:block[METHODS[i]].map(
            lambda s: display_state(i,s)) for i in FLOW_ORDER}, index=block.index)
        for first, second in pairwise(display.columns):
            joint = display.groupby([first, second],sort=True).size()
            assert joint.sum() == len(block)
            for (a,b), count in joint.items():
                records.append((reference, first, a, second, b, count))
        cohorts.append(display)
    pd.DataFrame(records, columns=["reference","left_method","left_output",
        "right_method","right_output","cells"]).to_csv(HERE/"D_flow_counts.csv", index=False)
    return cohorts


def pattern_table(wide):
    counts = Counter()
    for (_, ref), row in zip(wide.index, wide.itertuples(index=False,name=None)):
        hits = tuple(int(value == ref or value == (ref,)) for value in row[:6])
        counts[(hits + row[6:],ref)] += 1
    records = []
    for profile in set(k[0] for k in counts):
        n14, n16 = (counts[profile,r] for r in SUBTYPES)
        records.append((*profile, n14, n16, n14+n16))
    records.sort(key=lambda x: (-x[-1],-x[-3],x[:8]))
    frame = pd.DataFrame(records, columns=[*METHODS, "n_CD14", "n_CD16", "total"])
    assert len(frame) == 30 and frame.total.sum() == 1082
    assert (frame.iloc[:,:6].T @ frame.total).tolist() == [1068,1065,1022,559,121,0]
    frame.to_csv(HERE/"D_joint_patterns.csv", index=False)
    return frame


def calculate(tables):
    HERE.mkdir(exist_ok=True)
    cells = tables["cells"]
    part = cells[cells.dataset.str.endswith("/IFNB") & cells.reference.isin(SUBTYPES)]
    assert not part.kind.isin(["abstention","missing"]).any()
    wide = part.pivot(index=["cell_id","reference"],columns="method",values="state")
    wide = wide.loc[:,list(METHODS)]
    assert wide.shape == (1082,8) and wide.notna().all().all()
    ifnb = cells.loc[cells.dataset.str.endswith("/IFNB"),"reference"]
    assert set(wide["scGate"]) == {tuple(sorted(ifnb.unique()))}
    assert ifnb.nunique() == 13
    matrices = native_matrices(wide)
    return matrices, flow_tables(wide), pattern_table(wide)
