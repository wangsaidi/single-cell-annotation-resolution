"""Observed partitions and matched pair counts. No label harmonisation or oracle scores."""
from collections import Counter
from itertools import pairwise
import json
import numpy as np
import pandas as pd
from data import METHODS

DS = ("Baron_mouse", "Darmanis", "Silver", "Zhengmix4eq", "BATCH", "IFNB", "MARROW", "PANCREAS")
CASES = {"Silver": ("CD14+ Monocyte", "Dendritic"),"IFNB": ("CD4 Naive T", "CD4 Memory T")}
CHECK = {"Silver": [1455,1215,919,618,537,1936,629,629],
         "IFNB": [21324,23020,14025,56681,81380,174798,41192,92214]}


def pairs(counts):
    return int((counts*(counts-1)//2).sum())


def metrics(g):
    within=pairs(g.groupby('reference').size())
    between=len(g)*(len(g)-1)//2-within
    same=pairs(g.groupby(['reference','kind','state_json']).size())
    merged=pairs(g.groupby(['kind','state_json']).size())-same
    assert 0<=same<=within and 0<=merged<=between
    return dict(n=len(g), same_pairs=within, kept=same, different_pairs=between,
                merged=merged,separated=between-merged,retention=same/within,
                separation=(between-merged)/between)


def _id(x, labels, method):
    if method in METHODS[:4]:
        return ('I','II')[labels.index(x)] if x in labels else 'Other'
    if method in METHODS[4:6]:
        l,r=(label in x for label in labels)
        return ('Neither','I','II','Both')[int(l)+2*int(r)]
    return x


def dataframes(tables):
    if "_eight" in tables:
        return tables["_eight"]
    rows=[]; pairs_by_type=[]; links=[]; patterns=[]; native=[]; cellflows=[]; by_state=[]
    c=tables["cells"]
    assert c.kind.isin(['class','raw_name','set']).all()
    for x in c[c.kind.eq("set")].state.unique():
        assert list(x)==sorted(set(x))
    for ds in DS:
        part=c[c.dataset.str.endswith('/'+ds)]
        for m in METHODS:
            g=part[part.method.eq(m)]
            rows.append(dict(dataset=ds,method=m,**metrics(g)))
        if ds not in CASES:
            continue
        types=CASES[ds]
        focus=part[part.reference.isin(types)]
        merged=[]
        for m in METHODS:
            one=focus[focus.method.eq(m)].copy()
            key=dict(dataset=ds,method=m)
            d=metrics(one)
            for label,sub in one.groupby('reference'):
                den=len(sub)*(len(sub)-1)//2
                kept=pairs(sub.groupby(['kind','state_json']).size())
                pairs_by_type.append(dict(**key,reference=label,n=len(sub),pairs=den,kept=kept,
                                          retention=kept/den,other_type=next(t for t in types if t!=label),
                                          cross_pairs=d["different_pairs"],merged=d["merged"],separation=d["separation"]))
            left,right=[one[one.reference.eq(name)].sort_values('cell_id') for name in types]
            same=np.equal.outer(left.state_json.to_numpy(),right.state_json.to_numpy()).ravel()
            assert same.sum()==d["merged"] and len(same)==d["different_pairs"]
            merged.append(same)
        assert [int(x.sum()) for x in merged]==CHECK[ds]
        for j,(a,b) in enumerate(pairwise(METHODS)):
            for x in range(2):
                for y in range(2):
                    n=int(((merged[j]==x)&(merged[j+1]==y)).sum())
                    links.append(dict(dataset=ds,method1=a,method2=b,from_state=("Separated","Merged")[x],
                                  to_state=("Separated","Merged")[y],n_pairs=n,denominator=len(merged[j])))
        mask=np.array(merged,dtype=np.uint8).T
        for bits,k in Counter(np.packbits(mask,axis=1).ravel()).most_common():
            decisions=np.unpackbits(np.array([bits],dtype='uint8'))
            patterns.append(dict(dataset=ds,n_pairs=k,**dict(zip(METHODS,map(int,decisions)))))
        # Original per-cell names (including whitespace) are retained in the source table.
        # For the cell ribbons only, project labels/sets to the two focal types.
        wide=focus.pivot(index=["reference","cell_id"], columns="method",values="state").loc[:,list(METHODS)]
        for m in METHODS:
            wide[m]=wide[m].map(lambda x:_id(x,types,m))
        for ref in types:
            group=wide.loc[ref]
            for m in METHODS:
                for z,k in group[m].value_counts().items():
                    native.append(dict(dataset=ds,reference=ref,method=m,display_state=z,n_cells=int(k)))
            for a,b in pairwise(METHODS):
                for (x,y),n in group.groupby([a,b]).size().items():
                    cellflows.append(dict(dataset=ds,reference=ref,method1=a,method2=b,from_state=x,to_state=y,n_cells=int(n)))
        for (ref,m,kind,encoded),k in focus.groupby(["reference","method","kind","state_json"]).size().items():
            by_state.append(dict(dataset=ds,reference=ref,method=m,kind=kind,state_json=encoded,
                                 display_state=_id(json.loads(encoded),types,m),n_cells=int(k)))
    answer={name:pd.DataFrame(t) for name,t in [
             ("C_dataset_pairs",rows),("C_type_pairs",pairs_by_type),("C_pair_ribbons",links),
             ("C_joint_merged",patterns),("C_cell_nodes",native),
             ("C_cell_ribbons",cellflows),("C_native_counts",by_state)]}
    allpairs=answer["C_dataset_pairs"].groupby('dataset').first()
    assert allpairs.same_pairs.sum()==993257 and allpairs.different_pairs.sum()==4469325
    for ds,types in CASES.items():
        cells=answer['C_cell_ribbons'].query("dataset==@ds")
        links=answer['C_pair_ribbons'].query("dataset==@ds")
        size=answer['C_type_pairs'].query('dataset==@ds').groupby("reference").n.first()
        assert cells.groupby('method1').n_cells.sum().eq(size.sum()).all()
        assert links.groupby('method1').n_pairs.sum().eq(size.prod()).all()
        for ref in types:
            assert cells[cells.reference==ref].groupby('method1').n_cells.sum().eq(size[ref]).all()
    tables["_eight"]=answer
    return answer
