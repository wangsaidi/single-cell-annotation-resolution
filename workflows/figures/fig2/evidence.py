"""Derive and verify plotted summaries from the matched-cell archive."""
from pathlib import Path
import pandas as pd
import numpy as np
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
root=Path(__file__).resolve().parent
import sys
sys.path.insert(0, str(root.parent))
from current_panels import voting_table
D=root/'data'
S=root/'source_data'
S.mkdir(exist_ok=True)
matrix=pd.read_csv(root/'metadata'/'claim_to_evidence_matrix.tsv',sep='\t')
assert matrix.shape==(14,85)
assert (matrix.counts_toward_evidence_panel_target=='yes').sum()==13
x=pd.read_csv(D/'cells.csv.gz',dtype={'cell_id':str},keep_default_na=False)
archive=pd.read_csv(D/'summary.csv')
ds=archive.dataset.tolist()
assert len(x)==6785 and len(ds)==8 and not x.duplicated(['dataset','cell_id']).any()
assert x[['truth','actinn','raw','vote']].ne('').all().all()
def export(col,table):
 f=matrix.set_index('panel_id').loc[col,'plot_data_path']
 table.to_csv(root/f,index=False,float_format='%.14g',lineterminator='\n')
 return table
am=x.truth==x.actinn
cm=x.truth==x.raw
vm=x.truth==x.vote
x['pair']=2*(~am).astype(int)+(~cm).astype(int)
x['change']=2*(~cm).astype(int)+(~vm).astype(int)
x['same_call']=x.actinn==x.raw
assert x.pair.value_counts().sort_index().tolist()==[5990,167,206,422]
assert x.change.value_counts().sort_index().tolist()==[5713,483,194,395]
assert x.loc[x.pair.eq(3),'same_call'].sum()==313 and (~x.same_call).sum()==482
B1=export('b1',x.groupby(['dataset','pair','same_call']).size().rename('cells').reset_index())
for row in archive.itertuples():
 part=x[x.dataset==row.dataset]
 assert len(part)==row.n_test_cells
 assert part.pair.value_counts().reindex(range(4),fill_value=0).tolist()==[row.both_correct,row.only_first_correct,row.only_second_correct,row.neither_correct]
folds=pd.crosstab(x.dataset,x.fold).loc[ds]
voting = voting_table(root.parent, ds)
export('a1', voting.reset_index())
types=[]
for (d,t),g in x.groupby(['dataset','truth']):
 for k in ['actinn','raw']:
  n=len(g)
  calls=int(((x.dataset==d)&(x[k]==t)).sum())
  tp=int(g[k].eq(t).sum())
  types.append([d,t,k,n,calls,tp,n-tp,tp/n,tp/calls if calls else None,2*tp/(n+calls)])
A2=export('a2',pd.DataFrame(types,columns=['dataset','truth','method','n','calls','correct','errors','recall','precision','f1']))
assert len(A2)==128
assert set(A2.loc[A2.precision.isnull(),'truth'])=={'T_cell','gamma'}
M=x[x.dataset=='Baron_mouse'].copy()
I=x[x.dataset=='IFNB']
L=x[x.dataset=='Silver']
def confusion(z,code):
 order=z.truth.value_counts().index
 out=[]
 for k in ['actinn','raw']:
  tab=pd.crosstab(z.truth,z[k]).reindex(index=order,columns=order,fill_value=0)
  assert tab.values.sum()==len(z)
  rate=tab.div(tab.sum(axis=1),axis=0)
  assert np.allclose(rate.sum(axis=1),1)
  out.append(rate.values)
  if k=='actinn': records=[]
  for i,j in np.ndindex(tab.shape):records.append([k,i+1,j+1,order[i],order[j],tab.iat[i,j],rate.iat[i,j]])
 export(code,pd.DataFrame(records,columns=['method','row','column','truth','call','cells','rate']))
 return order,out
a3=confusion(M,'a3');a4=confusion(L,'a4')
s=A2[A2.dataset.isin(['Silver','IFNB'])].pivot(index=['dataset','truth'],columns='method',values='errors').reset_index()
s['total']=s.actinn+s.raw
A5=export('a5',s.sort_values('total',ascending=False,kind='stable').groupby('dataset').head(3))
B2=export('b2',L.groupby('pair').size().rename('cells').reset_index())
assert B2.cells.tolist()==[228,41,56,193]
def routes(df):
 d={}
 for key in ['actinn','raw']:
  z=df[df.truth!=df[key]]
  d[key]=z.groupby(['truth',key],sort=True).size().sort_values(ascending=False,kind='stable').head(4)
 return d
b3=routes(L)
assert [d.sum() for d in b3.values()]==[73,50]
export('b3',pd.DataFrame([[key,a,b,int(n)] for key,v in b3.items() for (a,b),n in v.items()],columns=['method','truth','call','cells']))
export('b4',I.sort_values(['truth','pair','cell_id']))
assert [I.pair.eq(j).sum() for j in (1,2)]==[68,68]
b5=routes(I)
assert set(b5['actinn'].index)==set(b5['raw'].index)
B5=export('b5',pd.DataFrame(sorted([[a,b,int(b5['actinn'][(a,b)]),int(b5['raw'][(a,b)])] for a,b in b5['actinn'].index],key=lambda row:-(row[2]+row[3])),columns=['truth','call','actinn','raw']))
sub=I[I.truth.isin(['DC','pDC','CD14 Mono','CD16 Mono'])]
assert len(sub)==1193
b6=[]
for k in ['actinn','raw']:
 n=int((sub[k]!=sub.truth).sum())
 dc=int(((sub.truth=='DC')&(sub[k]=='CD14 Mono')).sum())
 cd16=int(((sub.truth=='CD16 Mono')&(sub[k]=='CD14 Mono')).sum())
 b6.append([n,dc,cd16,n-dc-cd16])
assert b6==[[33,15,5,13],[35,16,9,10]]
export('b6',pd.DataFrame(b6,columns=['errors','DC_to_CD14','CD16_to_CD14','other']).assign(method=['actinn','raw']))
c1=x.change.value_counts().sort_index().to_numpy()
export('c1',x.groupby(['dataset','change']).size().rename('cells').reset_index())
C=pd.read_csv(D/'vote_clusters.csv')
assert len(C)==310
C['observed_errors']=C.n-C.voted_correct
C['minimum_errors']=C.n-C.modal_count
C['excess']=C.observed_errors-C.minimum_errors
assert [C.observed_errors.sum(),C.minimum_errors.sum(),C.excess.sum(),(C.excess>0).sum()]==[878,828,50,19]
assert np.allclose(C.modal_share,C.modal_count/C.n)
lookup=C.set_index(['dataset','cluster'])
ties=0
for key,z in x.groupby(['dataset','cluster']):
 r=lookup.loc[key]
 assert z.vote.nunique()==1 and z.vote.iloc[0]==r.vote
 assert (z.truth==z.vote).sum()==r.voted_correct
 assert len(z)==r.n and z.truth.value_counts().max()==r.modal_count
 ties+=int(len(z.raw.mode())>1)
 assert z.raw.mode().iloc[0]==r.vote
assert ties==17
export('c2',C)
M['rare']=M.truth.isin(['T_cell','activated_stellate','macrophage'])
rare=M[M.rare]
assert [rare[k].eq(rare.truth).sum() for k in ['actinn','raw','vote']]==[3,7,0]
assert sorted(rare.cluster.unique())==[21,22,26]
export('c3',M.sort_values(['cluster','change','cell_id']))
with ZipFile(S/'SourceData_Fig2.zip','w') as z:
 for p in sorted([*S.glob('*.csv'),*D.glob('*')]):
  z.writestr(ZipInfo(p.relative_to(root).as_posix()),p.read_bytes(),compress_type=ZIP_DEFLATED)
if __name__=='__main__':
 print(len(x),len(M),len(I),len(L),len(C))
 print(B5.to_string());print(b3)
 print(C[C.dataset.eq('Baron_mouse')&C.cluster.isin([21,22,26])])
