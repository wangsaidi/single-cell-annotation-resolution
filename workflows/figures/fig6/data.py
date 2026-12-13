"""Portable Figure 6 native outcomes, matched-cohort validation and matched outcomes."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
METHOD_GROUP = {"ACTINN":"A","CellTypist":"A","scANVI":"B","scSorter":"B",
                "AUCell":"C","scGate":"C","AICellType":"D","GPTCelltype":"D"}
METHODS = tuple(METHOD_GROUP)


def unpack_states(cells):
    """Decode exact strings and make sorted candidate sets hashable for plots."""
    def decode(encoded):
        native = json.loads(encoded)
        return tuple(native) if isinstance(native, list) else native
    values = {key:decode(key) for key in cells.state_json.unique()}
    return cells.assign(state=cells.state_json.map(values))


def validate_cohort(cells, summary):
    """Reconstruct all 64 archived scores from exact per-cell outcomes."""
    keys = ["dataset","cell_id"]
    ds_method = ["dataset","method"]
    assert len(cells) == 6785 * 8 and not cells.duplicated(keys+["method"]).any()
    assert set(cells.method) == set(METHODS) and cells.method.map(METHOD_GROUP).eq(cells.group).all()
    paired = cells.groupby(keys)
    assert paired.method.nunique().eq(8).all() and paired.reference.nunique().eq(1).all()
    assert len(summary) == 64 and not summary.duplicated(ds_method).any()
    assert summary.dataset.nunique() == 8 and summary.groupby("dataset").method.nunique().eq(8).all()
    assert summary.groupby("dataset").n_cells.first().sum() == 6785
    assert cells.reference.ne("").all() and cells.cell_id.ne("").all()
    ref = summary.set_index(ds_method)
    expected_kind = {m:("class" if i<4 else "set" if i<6 else "raw_name") for i,m in enumerate(METHODS)}
    for (ds,m), part in cells.groupby(ds_method, sort=False):
        r = ref.loc[(ds,m)]
        assert part.group.eq(r.group).all()
        assert set(part.kind).issubset({expected_kind[m], "missing", "abstention"})
        assert len(part) == r.n_cells and part.reference.nunique() == r.n_reference_classes
        # Distinguish missing and abstention explicitly from each other and from empty candidate sets.
        blocks = part.groupby(["kind","state_json"], sort=False).ngroup()
        assert blocks.nunique() == r.n_output_patterns
        assert part.kind.eq("missing").sum() == r.n_missing
        assert part.kind.eq("abstention").sum() == r.n_abstentions
        assert (part.kind.eq("set") & part.state_json.eq("[]")).sum() == r.n_empty_sets
        ari = adjusted_rand_score(part.reference, blocks)
        assert np.isclose(ari, r.adjusted_rand_index, atol=5.01e-9, rtol=0), (ds,m,ari,r.adjusted_rand_index)
    text = cells.loc[cells.group.eq("D")]
    clusters = text.pivot(index=keys,columns="method",values="input_cluster")
    assert clusters.ne("").all().all() and clusters.iloc[:,0].eq(clusters.iloc[:,1]).all()
    assert text.groupby(["dataset","method","input_cluster"]).state_json.nunique().eq(1).all()
    assert cells.loc[cells.group.ne("D"),"input_cluster"].eq("").all()


def load_data():
    """Validate shipped checksums, native cells, scores, then return frames."""
    report = json.loads((DATA/"verification.json").read_text(encoding="utf-8"))
    for filename, expected in report["artifact_sha256"].items():
        with (DATA/filename).open("rb") as stream:
            if hashlib.file_digest(stream,"sha256").hexdigest()!=expected:
                raise ValueError(f"Packaged Figure 6 data have changed: {filename}")
    kwargs = dict(keep_default_na=False, dtype={"cell_id":str,"input_cluster":str})
    cells = unpack_states(pd.read_csv(DATA/"cells.csv.gz",**kwargs))
    summary = pd.read_csv(DATA/"summary.csv",**kwargs)
    validate_cohort(cells,summary)
    tables = {"cells":cells,"summary":summary}
    assert summary.n_missing.eq(0).all()
    return tables


if __name__ == "__main__":
    load_data()
    print("Verified 64 ARIs and native-output counts on 6,785 matched cells.")
