"""Compute paired views, empirical counts and analytical maxima from the archived records."""
from itertools import combinations
import numpy as np
import pandas as pd
from data import METHODS
DATASETS={"D023":"Baron human","D029":"Baron mouse","D030":"Darmanis","D032":"Silver","D033":"Zhengmix4eq","D036":"BATCH","D039":"IFNB","D040":"MARROW","D044":"PANCREAS"}
FOCAL={"D023":(0,3),"D039":(0,1,7,9)}
REFERENCE=("CD14 Mono","CD16 Mono","Other")
CLUSTERS=("0","1","7","9")


def prepare(tables):
    frame = tables["paired_marker_audit"].copy()
    cluster = tables["cluster_bounds"]
    for key, method in zip(("aic", "gpt"), METHODS):
        col = key+"_cluster"
        names = cluster.loc[cluster.method.eq(method), ["dataset_id","n_cells","cluster","raw_emitted_name"]]
        names = names.rename(columns={"cluster":col,"raw_emitted_name":key})
        frame = frame.merge(names, on=["dataset_id",col,"n_cells"], validate="one_to_one")
        frame[key+"_size"] = frame.groupby(["dataset_id",key])[col].transform("size")
    frame["numeric_id"] = frame.aic_cluster.astype(int)
    frame = frame.sort_values(["dataset_id","numeric_id"])
    ref = tables["cluster_reference_counts"]
    ref = ref[ref.method.eq(METHODS[0]) & ref.dataset_id.eq("D023")]
    case = frame[frame.dataset_id.eq("D023") & frame.aic.eq("Acinar cells")]
    sub = ref.merge(case[["aic_cluster","aic","gpt"]], left_on="cluster",right_on="aic_cluster",
                    validate="many_to_one")
    sub["ref"] = sub.reference_category.where(sub.reference_category.isin(["alpha","acinar"]), "Other")
    counts = sub.groupby(["ref","gpt"]).n_cells.sum().unstack(fill_value=0)
    counts = counts.loc[["alpha","acinar","Other"],["- Ductal cells","- Acinar cells"]]
    assert len(frame)==88 and frame.n_cells.sum()==42481 and len(case)==2
    assert case.set_index("gpt").loc[list(counts.columns),"numeric_id"].tolist()==[0,3]
    assert counts.sum(axis=1).tolist()==[1341,923,23]
    return frame, counts


def pair_links(frame):
    """One row for every unordered cluster pair within the two selected datasets."""
    records=[]
    for dataset in ("D036","D039"):
        group=frame[frame.dataset_id.eq(dataset)].sort_values("numeric_id")
        for a,b in combinations(group.itertuples(),2):
            records.append((dataset,DATASETS[dataset],a.numeric_id,b.numeric_id,
                            a.aic,b.aic,a.gpt,b.gpt,a.aic==b.aic,a.gpt==b.gpt))
    pairs=pd.DataFrame(records,columns=["dataset_id","dataset","cluster_i","cluster_j",
                       "AICellType_i","AICellType_j","GPTCelltype_i","GPTCelltype_j",
                       "AICellType_same","GPTCelltype_same"])
    assert len(pairs)==153+136
    assert pairs.groupby("dataset_id")[["AICellType_same","GPTCelltype_same"]].sum().values.tolist()==[[5,13],[4,14]]
    return pairs


def rank_transitions(frame):
    """Count rank-to-rank matches using every paired cluster as a denominator."""
    matrices=[]
    for name,subset in (("All",frame),("BATCH",frame[frame.dataset_id.eq("D036")])):
        mat=np.zeros((10,10),dtype=int)
        for row in subset.itertuples():
            ai=row.aic_marker_genes.split("|")
            gpt=row.gpt_marker_genes.split("|")
            assert len(ai)==len(set(ai))==len(gpt)==len(set(gpt))==10
            positions={gene:i for i,gene in enumerate(gpt)}
            for j,gene in enumerate(ai):
                if gene in positions:
                    mat[j,positions[gene]]+=1
        matrices.append((name,len(subset),mat))
    assert [(int(mat.sum()),int(mat.trace())) for _,_,mat in matrices]==[(724,494),(169,141)]
    return matrices


def export_a(tables,directory):
    """Write all source pairs and all two hundred rank combinations, including zeros."""
    frame,_=prepare(tables)
    pair_links(frame).to_csv(directory/"Figure_5A4_same_name_pairs.csv",index=False,encoding="utf-8-sig")
    records=[]
    for name,n,mat in rank_transitions(frame):
        for (a,g),count in np.ndenumerate(mat):
            records.append((name,n,a+1,g+1,count,100*count/n))
    pd.DataFrame(records,columns=["cohort","n_clusters","AICellType_rank","GPTCelltype_rank",
                                  "n_clusters_with_match","percent_of_clusters"]).to_csv(
                directory/"Figure_5A5_marker_rank_transitions.csv",index=False,encoding="utf-8-sig")


def _bounds(tables):
    frame = tables["workflow_ceilings"]
    rows = [frame.loc[frame.method.eq(method)].set_index("dataset_id").loc[list(DATASETS)]
            for method in METHODS]
    for field in ("n_reference_cells", "structural_ceiling_numerator"):
        np.testing.assert_array_equal(rows[0][field], rows[1][field])
    den = rows[0].n_reference_cells.to_numpy()
    nums = np.column_stack((rows[0].structural_ceiling_numerator,
                            rows[0].name_only_ceiling_numerator, rows[1].name_only_ceiling_numerator))
    assert (nums[:, :1] >= nums[:, 1:]).all()
    return np.vstack((nums / den[:, None], nums.sum(axis=0) / den.sum())) * 100


def _composition(tables, dataset):
    refs = tables["cluster_reference_counts"]
    source = refs.loc[refs.dataset_id.eq(dataset) & refs.method.eq(METHODS[0])]
    counts = source.pivot(index="reference_category", columns="cluster",
                          values="n_cells").fillna(0)
    counts = counts.reindex(columns=sorted(counts.columns, key=int))
    ranked = counts.sum(axis=1).sort_values(ascending=False)
    grouped = counts.loc[ranked.index[:4]].copy()
    grouped.loc["Other"] = counts.loc[ranked.index[4:]].sum(axis=0)
    assert grouped.sum(axis=0).eq(counts.sum(axis=0)).all()
    return grouped.div(grouped.sum(axis=0), axis="columns")


def _purity_curves(tables):
    source = tables["cluster_bounds"]
    counts = source.loc[source.method.eq(METHODS[0])]
    curves = {}
    for dataset in DATASETS:
        clusters = counts.loc[counts.dataset_id.eq(dataset)]
        purity = clusters.modal_reference_count / clusters.n_cells
        weights = clusters.n_cells.groupby(purity).sum().sort_index()
        curves[dataset] = (np.r_[0, weights.index.to_numpy(), 1],
                           np.r_[0, np.cumsum(weights) / weights.sum(), 1])
    return curves


def _cluster_losses(tables):
    refs = tables["cluster_reference_counts"]
    meta = tables["cluster_bounds"]
    bounds = tables["workflow_ceilings"].set_index(["dataset_id", "method"])
    pool_bounds = tables["raw_name_group_bounds"].set_index(["dataset_id", "method"])
    results = []
    for ds in FOCAL:
        for method in METHODS:
            pair = ds, method
            chosen = refs.loc[refs.dataset_id.eq(ds) & refs.method.eq(method)]
            counts = chosen.pivot(index="cluster", columns="reference_category", values="n_cells")
            counts = counts.fillna(0).astype(int).sort_index(axis="columns")
            counts = counts.reindex(sorted(counts.index, key=int))
            names = meta.loc[meta.dataset_id.eq(ds) & meta.method.eq(method)]
            names = names.set_index("cluster").raw_emitted_name.loc[counts.index]
            pooled = counts.groupby(names).sum()
            # idxmax uses the first alphabetically ordered reference category at a tie.
            pool_modes = pooled.idxmax(axis=1)
            ties = pooled.eq(pooled.max(axis=1), axis=0).sum(axis=1)
            assigned = names.map(pool_modes)
            matches = [counts.loc[c, t] for c, t in assigned.items()]
            result = pd.DataFrame({
                "dataset_id": ds, "dataset": DATASETS[ds], "method": method,
                "cluster": counts.index, "raw_emitted_name": names.to_numpy(),
                "cluster_cells": counts.sum(axis=1).to_numpy(),
                "fixed_cluster_max_matches": counts.max(axis=1).to_numpy(),
                "pool_modal_reference": assigned.to_numpy(),
                "pool_modal_ties": names.map(ties).to_numpy(),
                "matches_at_pool_mode": matches,
            })
            result["attainable_matches_lost"] = (
                result.fixed_cluster_max_matches - result.matches_at_pool_mode
            )
            assert (result.attainable_matches_lost >= 0).all()
            row = bounds.loc[pair]
            assert result.fixed_cluster_max_matches.sum() == row.structural_ceiling_numerator
            assert result.matches_at_pool_mode.sum() == row.name_only_ceiling_numerator
            check = pool_bounds.loc[[pair]].set_index("raw_emitted_name").repeated_name_collapse_count
            observed = result.groupby("raw_emitted_name").attainable_matches_lost.sum()
            pd.testing.assert_series_equal(observed, check.sort_index(), check_names=False)
            results.append(result)
    return pd.concat(results, ignore_index=True)


def export_b(tables, directory):
    rates = pd.DataFrame(_bounds(tables), columns=["fixed_cluster_pct", "AICellType_name_only_pct",
                                                 "GPTCelltype_name_only_pct"])
    rates.insert(0, "dataset", [*DATASETS.values(), "Pooled"])
    rates.to_csv(directory / "Figure_5B1_plotted_bounds.csv", index=False, encoding="utf-8-sig")
    _cluster_losses(tables).to_csv(directory / "Figure_5B_cluster_bound_losses.csv",
                                   index=False, encoding="utf-8-sig")


def _counts_names_and_ranks(tables):
    ref = tables["ifnb_monocytes"].copy()
    ref["input_cluster"] = ref.input_cluster.astype(str)
    counts = ref.set_index("input_cluster").loc[list(CLUSTERS), list(REFERENCE)].to_numpy()
    labels = tables["cluster_bounds"].loc[lambda t: t.dataset_id.eq("D039")].copy()
    labels["cluster"] = labels.cluster.astype(str)
    names = labels.pivot(index="cluster", columns="method", values="raw_emitted_name")
    names = names.loc[list(CLUSTERS), list(METHODS)].to_numpy()
    markers = tables["paired_marker_audit"]
    row = markers.loc[markers.dataset_id.eq("D039") & markers.aic_cluster.astype(str).eq("9")].iloc[0]
    assert str(row.gpt_cluster) == "9" and int(row.n_cells) == counts[-1].sum()
    genes = (row.aic_marker_genes.split("|"), row.gpt_marker_genes.split("|"))
    assert {len(set(seq)) for seq in genes} == {10}
    return counts, names, genes


def _name_pools(counts, names):
    records = []
    for m, method in enumerate(METHODS):
        for raw in dict.fromkeys(names[:, m]):
            mask = names[:, m] == raw
            values = counts[mask].sum(axis=0)
            record = dict(method=method, raw_emitted_name=raw,
                          clusters="|".join(np.asarray(CLUSTERS)[mask]), n_cells=int(values.sum()))
            record.update(zip(REFERENCE, values))
            records.append(record)
    pools = pd.DataFrame(records)
    assert pools.groupby("method").n_cells.sum().eq(counts.sum()).all()
    return pools


def _minority_types(tables, counts, names):
    rows = tables["cluster_reference_counts"]
    f = rows[(rows.method == METHODS[0]) & (rows.dataset_id == "D039")
             & rows.cluster.isin(CLUSTERS[:2])]
    types = f.pivot(index="reference_category", columns="cluster", values="n_cells")
    types = types.reindex(columns=CLUSTERS[:2]).fillna(0).astype(int)
    assert np.array_equal(types.sum().to_numpy(), counts[:2].sum(axis=1))
    types = types.drop(list(REFERENCE[:2]))
    ranking = types.sum(axis=1).sort_values(ascending=False, kind="stable")
    top = list(ranking.index[:3])
    assert "DC" in top
    records = []
    for i, cluster in enumerate(CLUSTERS[:2]):
        for ref, value in types[cluster].items():
            n = int(counts[i].sum())
            records.append({"cluster":cluster, "cluster_total":n,
                            "other_total":int(counts[i,2]), "reference_category":ref,
                            "display_category":ref if ref in top else "Remaining",
                            "n_cells":int(value), "fraction_of_cluster":value / n,
                            METHODS[0]:names[i,0], METHODS[1]:names[i,1]})
    subtypes = pd.DataFrame(records)
    grouped = subtypes.pivot_table(index="display_category", columns="cluster",
                                    values="n_cells", aggfunc="sum", fill_value=0)
    grouped = grouped.loc[top+["Remaining"], list(CLUSTERS[:2])]
    assert np.array_equal(grouped.sum().to_numpy(), counts[:2, 2])
    return subtypes, grouped


def export_c(tables, directory):
    counts, names, _ = _counts_names_and_ranks(tables)
    _name_pools(counts,names).to_csv(directory/"Figure_5C_focal_name_composition.csv",
                                     index=False,encoding="utf-8-sig")
    subtypes,_ = _minority_types(tables,counts,names)
    subtypes.to_csv(directory/"Figure_5C_CD14_rich_other_reference_cells.csv",
                    index=False,encoding="utf-8-sig")
