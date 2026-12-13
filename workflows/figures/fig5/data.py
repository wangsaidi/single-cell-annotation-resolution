"""Read the archived text-naming benchmark and verify the numbers used in Figure 5."""
from pathlib import Path
import hashlib
import json
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
METHODS = ("AICellType", "GPTCelltype")
KEYS = ("cluster", "input_cluster", "aic_cluster", "gpt_cluster", "cell_id")
FOCAL_IDS = ["0", "1", "7", "9"]


def read_csv(path):
    return pd.read_csv(path, keep_default_na=False, dtype={key: str for key in KEYS})


def load_data():
    stamps=json.loads((DATA/"verification_report.json").read_text(encoding="utf-8"))
    for filename,digest in stamps["generated_artifact_sha256"].items():
        if hashlib.sha256((DATA/filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Archived input has changed: {filename}.")
    tables = {p.stem: read_csv(p) for p in sorted(DATA.glob("*.csv"))}
    tables["cell_level_audit"] = read_csv(DATA / "cell_level_audit.csv.gz")
    return tables


def verify(tables):
    """Recompute both ceilings and the four-cluster case from paired cell records."""
    audit = tables["pair_input_audit"]
    included = audit[audit.primary_within_workflow_panel.eq(True)]
    cells = tables["cell_level_audit"].copy()
    cells = cells[cells.dataset_id.isin(included.dataset_id)]
    assert len(included) == 9 and included.n_reference_cells.sum() == 42481
    assert len(cells) == 2*42481 and not cells.duplicated(["dataset_id","method","cell_id"]).any()
    assert not (cells.is_abstention | cells.is_missing_output).any()
    assert set(cells.method) == set(METHODS)
    pairs = cells.pivot(index=["dataset_id","cell_id"], columns="method",
                        values=["input_cluster","reference_category"])
    assert pairs.notna().all().all()
    for col in ("input_cluster", "reference_category"):
        assert pairs[col][METHODS[0]].eq(pairs[col][METHODS[1]]).all()
    markers = tables["paired_marker_audit"]
    assert len(markers) == 88 and markers.ordered_markers_equal.sum() == 31
    assert not markers.duplicated(["dataset_id","aic_cluster"]).any()
    assert not included.strict_controlled_pair_eligible.any()
    ordered=markers.aic_marker_genes.str.split("|",regex=False)
    second=markers.gpt_marker_genes.str.split("|",regex=False)
    assert markers.ordered_markers_equal.eq(ordered==second).all()
    assert markers.marker_sets_equal.eq([set(a)==set(b) for a,b in zip(ordered,second)]).all()
    assert cells.groupby(["dataset_id","method","input_cluster"]).raw_emitted_name.nunique().eq(1).all()
    record = ["dataset_id","method"]
    source_rows=tables["cluster_bounds"].rename(columns={"cluster":"input_cluster"})
    blocks=record+["input_cluster"]
    real_names=cells.groupby(blocks,sort=True).raw_emitted_name.first()
    pd.testing.assert_series_equal(real_names,source_rows.set_index(blocks).raw_emitted_name.sort_index())
    per_type=cells.groupby(blocks+["reference_category"]).size()
    ref_counts=tables["cluster_reference_counts"].rename(columns={"cluster":"input_cluster"})
    pd.testing.assert_series_equal(per_type,ref_counts.set_index(blocks+["reference_category"]).n_cells.sort_index(),check_names=False)
    name_cells=cells.groupby(record+["raw_emitted_name"]).size()
    raw=tables["raw_name_group_bounds"].set_index(record+["raw_emitted_name"]).sort_index()
    pd.testing.assert_series_equal(name_cells,raw.n_cells,check_names=False)
    archived = tables["workflow_ceilings"].set_index(record).sort_index()
    def numerators(frame, key):
        counts = frame.groupby(record+[key,"reference_category"]).size()
        return counts.groupby(level=[0,1,2]).max().groupby(level=[0,1]).sum().sort_index()
    for key,column in (("input_cluster","structural_ceiling_numerator"),
                       ("raw_emitted_name","name_only_ceiling_numerator")):
        actual = numerators(cells, key)
        pd.testing.assert_series_equal(actual, archived[column], check_names=False)
    totals = archived.groupby("method")[["structural_ceiling_numerator","name_only_ceiling_numerator"]].sum()
    assert totals.loc["AICellType"].tolist()==[36611,35386]
    assert totals.loc["GPTCelltype"].tolist()==[36611,33582]

    focus = cells[cells.dataset_id.eq("D039") & cells.input_cluster.isin(FOCAL_IDS)].copy()
    focus["type"] = focus.reference_category.where(focus.reference_category.isin(["CD14 Mono","CD16 Mono"]),"Other")
    truth = pd.crosstab(focus.loc[focus.method.eq(METHODS[0]),"input_cluster"],
                        focus.loc[focus.method.eq(METHODS[0]),"type"]).loc[FOCAL_IDS]
    archived_focus = tables["ifnb_monocytes"].set_index("input_cluster").loc[FOCAL_IDS,truth.columns]
    pd.testing.assert_frame_equal(truth, archived_focus, check_names=False)
    assert truth.sum().sum()==5518 and truth.to_numpy().tolist()==[[2205,13,65],[2144,17,37],[5,524,7],[4,490,7]]
    names = focus.drop_duplicates(["input_cluster","method"]).pivot(
        index="input_cluster", columns="method",values="raw_emitted_name").loc[FOCAL_IDS]
    assert names.AICellType.tolist()==["Monocytes","Dendritic Cells","Non-classical Monocytes","Non-classical Monocytes"]
    assert names.GPTCelltype.tolist()==["Monocytes  "]*4
    assert numerators(focus,"input_cluster").tolist()==[5363,5363]
    assert numerators(focus,"raw_emitted_name").tolist()==[5363,4358]
    case = truth.join(names)
    case.insert(0, "cells", truth.sum(axis=1))
    return case


if __name__ == "__main__":
    print(verify(load_data()).to_string())
