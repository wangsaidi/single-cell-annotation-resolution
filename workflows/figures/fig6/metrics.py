"""Recompute observed eight-method agreement, ranks and cell-type contrasts."""
from itertools import combinations
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score
from data import METHODS, ROOT, load_data

R = range(8)
PAIRS = list(combinations(R,2))
WITHIN = [(j,j+1) for j in range(0,8,2)]
CROSS = [(i,j) for i,j in PAIRS if i//2!=j//2]
DS = ("Baron mouse","Darmanis","Silver","Zhengmix4eq","BATCH","IFNB","MARROW","PANCREAS")


FOCUS = [
    ("Baron mouse","alpha","gamma","Alpha","Gamma"),
    ("Darmanis","OPC","oligodendrocytes","OPC","Oligodendrocytes"),
    ("Silver","CD4+/CD25 T Reg","CD4+/CD45RA+/CD25- Naive T","Regulatory T","Naive CD4+ T"),
    ("Zhengmix4eq","regulatory.t","naive.cytotoxic","Regulatory T","Naive cytotoxic"),
    ("BATCH","Cytotoxic T cell","Natural killer cell","Cytotoxic T","NK"),
    ("IFNB","B","B Activated","B","B Activated"),
    ("MARROW","GMP","CMP","GMP","CMP"),
    ("PANCREAS","Pre-endocrine","Beta","Pre-endocrine","Beta"),
]
def count_pairs(labels):
    n = np.bincount(labels.astype(int))
    return int((n*(n-1)//2).sum())


def agreement(tables):
    if "_method_pairs" in tables:
        return tables["_method_pairs"]
    cells=tables["cells"]
    all_sets=sorted(cells.dataset.unique())
    assert tuple(s.split("/")[-1].replace("Baron_mouse","Baron mouse") for s in all_sets)==DS
    n=np.zeros(8,int)
    ari=np.ones((8,8,8))
    retained=np.ones_like(ari)
    diverse=np.zeros_like(ari)
    rows=[]
    for k,ds in enumerate(all_sets):
        src=cells.loc[cells.dataset==ds].copy()
        assert src.kind.ne("missing").all()
        src["out"]=src.groupby(["kind","state_json"],sort=False).ngroup()
        X=src.pivot(index="cell_id",columns="method",values="out")[list(METHODS)]
        assert X.notna().all(axis=None)
        n[k]=len(X)
        ids=[pd.factorize(X[m])[0] for m in METHODS]
        counts=[count_pairs(column) for column in ids]
        for i,j in PAIRS:
            x,y=ids[i],ids[j]
            a,b=counts[i],counts[j]
            both=count_pairs(x*(y.max()+1)+y)
            N=int(n[k]*(n[k]-1)//2)
            assert 0<=both<=min(a,b) and N-a-b+both>=0 and min(a,b)>0
            score=adjusted_rand_score(x,y)
            calc=(both-a*b/N)/(.5*(a+b)-a*b/N)
            assert np.isclose(score,calc,rtol=0,atol=1.e-11) and 0<=score<=1
            ari[k,i,j]=ari[k,j,i]=score
            retained[k,i,j]=both/a
            retained[k,j,i]=both/b
            diverse[k,i,j]=diverse[k,j,i]=(a+b-2*both)/N
            rows.append(dict(dataset=ds,cells=int(n[k]),method_1=METHODS[i],method_2=METHODS[j],
                     class_1="ABCD"[i//2],class_2="ABCD"[j//2],same_class=i//2==j//2,
                     cell_pairs=N,grouped_by_both=both,grouped_only_by_1=a-both,
                     grouped_only_by_2=b-both,separated_by_both=N-a-b+both,
                     ari=score,conditional_2_given_1=both/a,conditional_1_given_2=both/b,
                     disagreement=diverse[k,i,j]))
    assert n.sum()==6785 and n[2]==518 and n[5]==2800
    peers=ari[:,R,np.arange(8)^1]
    across=np.stack([ari[:,i,[j for j in R if i//2!=j//2]].mean(1) for i in R],axis=1)
    assert peers.shape==across.shape==(8,8)
    pooled=ari.mean(0)
    rankings=sorted(PAIRS,key=lambda ij:-pooled[ij])
    dsdf=pd.DataFrame(rows)
    assert len(dsdf)==224
    summary=[]
    for rank,(i,j) in enumerate(rankings,1):
        values=ari[:,i,j]
        summary.append(dict(order=rank,method_1=METHODS[i],method_2=METHODS[j],
          same_class=i//2==j//2,mean_ari=values.mean(),min_ari=values.min(),max_ari=values.max(),
          mean_disagreement=diverse[:,i,j].mean(),mean_conditional_2_given_1=retained[:,i,j].mean(),
          mean_conditional_1_given_2=retained[:,j,i].mean()))
    source=[]
    for k in R:
        for i in R:
            source.append(dict(dataset=all_sets[k],method=METHODS[i],partner=METHODS[i^1],
                    within_ari=peers[k,i],mean_cross_ari=across[k,i],within_minus_cross=peers[k,i]-across[k,i]))
    out=dict(ari=ari,retain=retained,discord=diverse,n=n,peer=peers,cross=across,
            mean=pooled,rank=rankings,src={"pairwise_by_dataset":dsdf,"pairwise_means":pd.DataFrame(summary),
                                         "within_minus_across":pd.DataFrame(source)})
    tables["_method_pairs"]=out
    return out


def analyse(tables=None):
    if tables is None: tables=load_data()
    cells=tables["cells"]
    d=agreement(tables)
    frames=d["src"]
    ranks=[]
    for i,m in enumerate(METHODS):
        ordered=sorted((j for j in R if j!=i),key=lambda j:-d["mean"][i,j])
        ranks.append(ordered)
    d["partners"]=np.array(ranks)
    records=[]
    for i,order in enumerate(ranks):
        values=d["mean"][i,order]
        for k,j in enumerate(order):
            records.append(dict(method=METHODS[i],partner=METHODS[j],
                                rank=int(1+sum(values>values[k])),
                                tied=bool(sum(values==values[k])>1),
                                same_class=(i//2==j//2),mean_ari=values[k]))
    frames['ordered_partners']=pd.DataFrame(records)
    assert sum(r['tied'] for r in records)==2
    assert all(r['method']=='scGate' and r['rank']==1 for r in records if r['tied'])
    counts=[]; sizes=[]; fractions=[]
    for ds,x,y,display1,display2 in FOCUS:
        part=cells[cells.dataset.str.endswith('/'+ds.replace("Baron mouse","Baron_mouse"))]
        sub=part[part.reference.isin([x,y])].copy()
        sub["output"]=sub.groupby(["kind","state_json"],sort=False).ngroup()
        wide=sub.pivot(index=["reference","cell_id"],columns="method",values="output").loc[:,list(METHODS)]
        assert wide.notna().all().all()
        left,right=[wide.loc[t].to_numpy() for t in [x,y]]
        n,m=len(left),len(right)
        sizes.append([n,m])
        same=np.sum(left[:,None,:]==right[None,:,:],axis=(0,1))
        fractions.append(same/(n*m))
        for j,method in enumerate(METHODS):
            g=sub[sub.method==method]
            ct=pd.crosstab(g.reference,g.output).loc[[x,y]].to_numpy()
            assert np.dot(*ct)==same[j]
            counts.append(dict(dataset=ds,method=method,type_x=x,type_y=y,display_x=display1,
                               display_y=display2,n_x=n,n_y=m,xy_pairs=n*m,xy_identical=same[j],
                               identical_percent=100*same[j]/(n*m)))
    d['fraction']=np.array(fractions)
    d['sizes']=sizes
    frames["biological_contrasts"]=pd.DataFrame(counts)
    shared=cells[cells.dataset.str.endswith('/Silver') & cells.method.isin(METHODS[-2:])]
    names=shared.pivot(index='cell_id',columns='method',values='state_json').reset_index()
    counts=names.groupby(list(METHODS[-2:])).size().rename("cells").reset_index()
    assert len(counts)==7 and counts.cells.sum()==518
    assert d['ari'][2,6,7]==1
    import json
    assert counts.loc[(counts.AICellType.map(json.loads).str.rstrip()=='T cells')&
                      (counts.GPTCelltype.map(json.loads).str.rstrip()=='Monocyte/Dendritic Cell'),
                      'cells'].tolist()==[230]
    frames["Silver_original_names"]=counts
    assert len(frames['pairwise_by_dataset'])==224
    assert len(frames["within_minus_across"])==64
    assert len(frames["biological_contrasts"])==64
    out=ROOT/'source_data'
    out.mkdir(exist_ok=True)
    for key,frame in frames.items():
        frame.to_csv(out/('A_'+key+'.csv'),index=False,encoding='utf-8-sig')
    return d


if __name__=="__main__":
    print(analyse()["src"]["Silver_original_names"].to_string(index=False))
