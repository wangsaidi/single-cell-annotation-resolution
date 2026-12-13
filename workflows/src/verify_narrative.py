"""Recalculate quantities highlighted in the article from the archived figure data."""
from pathlib import Path
from zipfile import ZipFile
import pandas as pd
import io,csv,json
from collections import Counter
R=Path(__file__).resolve().parents[1]
def readfigure(i,name):
    with ZipFile(R/'source_data'/f'inputs_{i}.zip') as a:
        buf=a.read(next(s for s in a.namelist() if s.endswith(name)))
    return pd.read_csv(io.BytesIO(buf),compression='gzip' if name.endswith('.gz') else None,keep_default_na=False)
output=[]
def check(fig,term,val,expect):
    assert int(val)==expect,(term,val,expect)
    output.append((fig,term,int(val)))
v=readfigure(2,'data/cells.csv.gz')
wrong=(v.raw!=v.truth).sum()
voted=(v.vote!=v.truth).sum()
floor=len(v)-v.groupby(['dataset','cluster','truth']).size().groupby(level=[0,1]).max().sum()
for term,val,expected in [('indiv_errors',wrong,589),('voted_errors',voted,878),('best_cluster_errors',floor,828),('net_increase',voted-wrong,289),('min_increase',floor-wrong,239),('excess',voted-floor,50)]:
    check(2,term,val,expected)
m=v[v.dataset=='Baron_mouse']
ids=m.loc[m.truth=='T_cell','cluster'].unique()
assert len(ids)==1
t=m[m.cluster.isin(ids)]
check(2,'mouse_T_cluster_T',sum(t.truth=='T_cell'),2)
check(2,'mouse_T_cluster_B',sum(t.truth=='B_cell'),5)
check(2,'mouse_T_cluster_all',len(t),7)
x=readfigure(3,'data/cells.csv.gz')
ifnb=x[x.dataset=='IFNB']
for meth,all_,good,other in [('scanvi',1112,1030,76),('scsorter',3472,1042,2324)]:
    t=ifnb[ifnb[meth]=='CD16 Mono']
    check(3,meth+'_CD16_total',len(t),all_)
    check(3,meth+'_CD16_from_CD16',sum(t.truth=='CD16 Mono'),good)
    check(3,meth+'_CD16_from_CD14',sum(t.truth=='CD14 Mono'),other)
check(3,'paired_CD14_CD14_CD16',sum((ifnb.truth=='CD14 Mono')&(ifnb.scanvi=='CD14 Mono')&(ifnb.scsorter=='CD16 Mono')),2163)
check(3,'additional_CD16_net',3472-1112,2360)
check(3,'additional_CD16_from_CD14_net',2324-76,2248)
g=readfigure(4,'data/paired_candidate_sets.csv.gz')
t=g[g.dataset=='Baron']
c=t[t.aucell=='gamma']
check(4,'AUCell_gamma_only',len(c),352)
check(4,'AUCell_gamma_from_gamma',sum(c.truth=='gamma'),70)
check(4,'AUCell_gamma_from_beta',sum(c.truth=='beta'),169)
check(4,'ref_gamma',sum(t.truth=='gamma'),255)
check(4,'scGate_gamma_only',sum(t.scgate=='gamma'),0)
check(4,'scGate_gamma_retained',sum('gamma' in s.split(';') for s in t.loc[t.truth=='gamma','scgate']),253)
p=readfigure(5,'data/ifnb_monocytes.csv')
assert p.input_cluster.tolist()==[0,1,7,9]
check(5,'four_clusters',p.iloc[:,1:].to_numpy().sum(),5518)
check(5,'cluster_maximum',p.iloc[:,1:].max(axis=1).sum(),5363)
check(5,'one_name_maximum',p.iloc[:,1:].sum().max(),4358)
for i,k in [(7,519),(9,486)]:
    t=p[p.input_cluster==i]
    check(5,'cluster_'+str(i)+'_loss',(t['CD16 Mono']-t['CD14 Mono']).sum(),k)
y=readfigure(5,'data/cluster_reference_counts.csv')
t=y[(y.dataset.str.endswith('IFNB'))&(y.method=='AICellType')&(y.cluster.astype(str)=='1')]
for k,count in [('CD14 Mono',2144),('DC',15)]:
    check(5,'AICellType_cluster_1_'+k,t.loc[t.reference_category==k,'n_cells'].sum(),count)
check(5,'AICellType_cluster_1_total',t.n_cells.sum(),2198)
import sys
article=Path(sys.argv[1]).resolve()
base=article.parent/'checks'
f=pd.read_csv(base/'07_Fig5_S14.csv')
for method,cap in [('AICellType',35386),('GPTCelltype',33582)]:
    t=f.loc[f.method==method]
    check(5,'pooled_n_'+method,t.N.sum(),42481)
    check(5,'pooled_cluster_'+method,t['Cluster max count'].sum(),36611)
    check(5,'pooled_name_'+method,t['Name max count'].sum(),cap)
z=readfigure(6,'data/cells.csv.gz')
z=z[z.dataset.str.endswith('IFNB')]
for meth,num in [('AICellType',195030),('GPTCelltype',235),('AUCell',189159),('scGate',0)]:
    t=z[z.method==meth]
    d14,d16=[Counter(t.loc[t.reference==r,'state_json']) for r in ('CD14 Mono','CD16 Mono')]
    assert (sum(d14.values()),sum(d16.values()))==(847,235)
    check(6,meth+'_different',847*235-sum(n*d16[k] for k,n in d14.items()),num)
    if meth=='AICellType':check(6,'AICellType_CD14_named_DC',d14[json.dumps('Dendritic Cells')],427)
base.mkdir(exist_ok=True)
with (base/'15_narrative_counts.csv').open('w',encoding='utf-8-sig',newline='') as fp:
    w=csv.writer(fp)
    w.writerow(['figure','quantity','count'])
    w.writerows(output)
print('Verified',len(output),'counts and numerical contrasts highlighted in the review.')
