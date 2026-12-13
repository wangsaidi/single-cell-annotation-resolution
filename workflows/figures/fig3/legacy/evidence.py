"""Build the directly plotted population, immune-route and pancreatic RNA source tables."""
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def load_data():
    cells = pd.read_csv(DATA / "cells.csv.gz", dtype={"cell_id":str}, keep_default_na=False)
    assert len(cells) == 42481 and not cells.duplicated(["dataset","cell_id"]).any()
    assert cells.dataset.nunique() == 9 and cells.groupby("dataset").fold.nunique().eq(5).all()
    return {"cells": cells}


def verify_and_export(cells, target):
    target.mkdir(parents=True, exist_ok=True)
    populations = []
    for dataset, cohort in cells.groupby("dataset", sort=True):
        for label, ref in cohort.groupby("truth", sort=True):
            ua, ub = ref.scanvi.eq(label), ref.scsorter.eq(label)
            row = dict(dataset=dataset, reference_label=label, reference_n=len(ref),
                       both_match=int((ua&ub).sum()), scANVI_only=int((ua&~ub).sum()),
                       scSorter_only=int((ub&~ua).sum()), neither_match=int((~ua&~ub).sum()))
            for method,correct,called in [("scANVI",ua,cohort.scanvi),("scSorter",ub,cohort.scsorter)]:
                pool=int(called.eq(label).sum())
                tp=int(correct.sum())
                row.update({method+"_called":pool, method+"_matched":tp, method+"_recall":tp/len(ref),
                            method+"_precision":tp/pool if pool else None, method+"_net":pool-len(ref)})
            row["recall_gap_pp"] = 100*(row["scANVI_recall"]-row["scSorter_recall"])
            populations.append(row)
    all_labels = pd.DataFrame(populations)
    assert len(all_labels)==79 and all_labels.reference_n.sum()==len(cells)
    assert [int(f.sum()) for f in [all_labels.recall_gap_pp.gt(0),
            all_labels.recall_gap_pp.lt(0),all_labels.recall_gap_pp.eq(0)]] == [50,22,7]
    assert all_labels.groupby("dataset").recall_gap_pp.apply(lambda v:v.lt(0).any() and v.gt(0).any()).all()
    all_labels.to_csv(target/"A_population_comparisons.csv",index=False)

    immune=cells[cells.dataset.eq("IFNB")]
    routes=immune.groupby(["truth","scanvi","scsorter"],as_index=False).size().rename(columns={"size":"cells"})
    assert routes.cells.sum()==13999
    for ref,first,second,n in [
            ("CD14 Mono","CD14 Mono","CD16 Mono",2163),
            ("CD4 Memory T","CD4 Memory T","CD4 Naive T",433),
            ("T activated","T activated","CD4 Naive T",120)]:
        assert (immune.truth.eq(ref)&immune.scanvi.eq(first)&immune.scsorter.eq(second)).sum()==n
    routes.to_csv(target/"B_IFNB_reference_and_paired_calls.csv",index=False)
    panc=cells[cells.dataset.eq("PANCREAS")].set_index("cell_id")
    rna=pd.read_csv(DATA/"pancreas_counts.csv",index_col="cell_id")
    pca=pd.read_csv(DATA/"pancreas_pca.csv",index_col="cell_id")
    assert len(panc)==2087 and len(rna)==627 and rna.index.is_unique
    assert pca.index.is_unique and set(pca.index)==set(rna.index) and rna.index.isin(panc.index).all()
    pc=panc.loc[rna.index,["truth","scanvi","scsorter","fold"]].join(pca).join(rna).rename_axis("cell_id")
    genes=["Neurog3","Ins1","Ins2","Iapp"]
    def groups(d):
        a,b=d.scanvi.eq("Beta"),d.scsorter.eq("Beta")
        ap,bp=d.scanvi.eq("Pre-endocrine"),d.scsorter.eq("Pre-endocrine")
        return {"scANVI Beta":a,"scSorter Beta":b,"shared Beta":a&b,
                "additional scSorter Beta":~a&b,
                "scANVI Pre":ap,"scSorter Pre":bp,
                "ref Pre / both Pre":d.truth.eq("Pre-endocrine")&ap&bp,
                "ref Pre / scANVI Pre / scSorter Beta":d.truth.eq("Pre-endocrine")&ap&b,
                "ref Beta / both Beta":d.truth.eq("Beta")&a&b}
    app=groups(panc)
    assert [int(app[g].sum()) for g in ["scANVI Beta","scSorter Beta","shared Beta"]]==[590,888,590]
    assert panc.loc[app["additional scSorter Beta"],"truth"].value_counts().to_dict()=={
        "Pre-endocrine":277,"Beta":20,"Ngn3 high EP":1}
    stats=[]
    for g,mask in groups(pc).items():
        d=pc.loc[mask]
        for gene in genes:
            n=int(d[gene].gt(0).sum())
            stats.append(dict(group=g,gene=gene,all_assigned=int(app[g].sum()),
                              RNA_matched=len(d),RNA_positive=n,detected_fraction=n/len(d)))
    marker=pd.DataFrame(stats)
    vals=marker[marker.gene.eq("Ins2")].set_index("group")
    for label,k,n in [("scANVI Beta",108,165),("scSorter Beta",115,255),("additional scSorter Beta",7,90)]:
        assert (vals.loc[label,"RNA_positive"],vals.loc[label,"RNA_matched"])==(k,n)
    marker.to_csv(target/"C_pancreas_detection.csv",index=False)
    pc.to_csv(target/"C_pancreas_common_coordinates_and_RNA.csv")


if __name__=="__main__":
    verify_and_export(load_data()["cells"], ROOT/"source_data")
