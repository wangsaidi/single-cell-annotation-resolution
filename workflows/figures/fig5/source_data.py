"""Export the plotted records with original cluster IDs, raw names and denominators."""
from pathlib import Path
import pandas as pd

from data import ROOT, METHODS, verify


def export(tables, case=None):
    directory = ROOT / "source_data"
    directory.mkdir(exist_ok=True)
    def save(table, name):
        table.to_csv(directory / (name + ".csv"), index=False, encoding="utf-8-sig")

    pairs = tables["paired_marker_audit"].rename(columns={"aic_cluster":"cluster"}).copy()
    assert pairs["cluster"].equals(pairs["gpt_cluster"])
    columns = ["dataset_id","cluster"]
    groups = tables["cluster_bounds"]
    for method in METHODS:
        rows = groups.loc[groups.method.eq(method)].copy()
        rows["clusters_per_name"] = rows.groupby(["dataset_id","raw_emitted_name"]).cluster.transform("size")
        pairs = pairs.merge(rows[columns+["raw_emitted_name","clusters_per_name"]].rename(
            columns={"raw_emitted_name":method,"clusters_per_name":method+"_clusters_per_name"}),
            on=columns,validate="one_to_one")
    pairs["shared_top10"] = [len(set(x.split("|")) & set(y.split("|"))) for x,y in zip(
        pairs.aic_marker_genes,pairs.gpt_marker_genes)]
    save(pairs[columns+["n_cells",*METHODS]+[m+"_clusters_per_name" for m in METHODS]+
               ["aic_marker_genes","gpt_marker_genes","ordered_markers_equal","marker_sets_equal","shared_top10"]],
         "Figure_5A_paired_clusters")

    refs = tables["cluster_reference_counts"]
    cohort = refs[refs.method.eq(METHODS[0])].copy()
    selected = pairs[(pairs.dataset_id=="D023") & (pairs.AICellType=="Acinar cells")]
    assert set(selected.cluster)=={"0","3"}
    acinar = selected[columns+list(METHODS)].merge(cohort[columns+["reference_category","n_cells"]],on=columns,
                                                  validate="one_to_many")
    assert acinar.n_cells.sum()==2287
    save(acinar,"Figure_5A_Baron_name_pool")
    rates = tables["workflow_ceilings"]
    save(rates[["dataset_id","dataset","method","n_reference_cells","n_input_clusters",
                "structural_ceiling_numerator","name_only_ceiling_numerator","structural_ceiling",
                "name_only_ceiling"]],"Figure_5B_theoretical_bounds")
    save(cohort.loc[cohort.dataset_id.isin(["D023","D039"]),["dataset_id","cluster","reference_category","n_cells"]],
         "Figure_5B_reference_counts")
    save(groups.loc[groups.method.eq(METHODS[0]),columns+["n_cells","modal_reference_count","cluster_purity"]],
         "Figure_5B_purity")
    if case is None:
        case = verify(tables)
    save(case.reset_index(),"Figure_5C_IFNB_names_and_counts")
    row = pairs.loc[pairs.dataset_id.eq("D039") & pairs.cluster.eq("9")].iloc[0]
    order_a,order_g = row.aic_marker_genes.split("|"),row.gpt_marker_genes.split("|")
    assert set(order_a)==set(order_g) and len(set(order_a))==10
    save(pd.DataFrame({"gene":order_a, METHODS[0]+"_rank":range(1,11),
                       METHODS[1]+"_rank":[order_g.index(g)+1 for g in order_a]}),
         "Figure_5C_IFNB_cluster9_marker_ranks")
