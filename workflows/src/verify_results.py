"""Recompute the numerical results from the archived benchmark outputs.
Requires pandas, numpy, scipy, scikit-learn, openpyxl. No model fitting.
The optional local method files and scCATCH archive are used only when present.
"""
import json,hashlib,io,re,tarfile,gzip,math
from pathlib import Path
from zipfile import ZipFile
from itertools import product
from fractions import Fraction
from collections import Counter
import pandas as pd
import numpy as np
from sklearn.metrics import adjusted_rand_score
import openpyxl
if not __debug__: raise ValueError("Run without -O.")
import os
import sys
base=Path(__file__).resolve().parents[1]
P=Path(sys.argv[1]).resolve()
B=Path(os.environ.get('BENCHMARK_ROOT',base/'benchmark'/'benchmark'))

out=P.parent/'checks'
out.mkdir(exist_ok=True)
def write(name,rows):
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.12g',lineterminator='\n')
def sha(x):return hashlib.sha256(x).hexdigest()
class Store:
    def namelist(self):return [x.relative_to(base).as_posix() for x in (base/'scGate').rglob('*') if x.is_file()]
    def read(self,file):return (base/file).read_bytes()
arc=Store()
ba=ZipFile(base/'source_data/baseline_records.zip')
figz={i:ZipFile(base/'source_data'/f'inputs_{i}.zip') for i in range(2,7)}
def df(z,file,types=str,**kw):
    f,=[s for s in z.namelist() if s.endswith(file)]
    data=pd.read_csv(io.BytesIO(z.read(f)),compression="gzip" if f.endswith('gz') else None,keep_default_na=False,dtype=types,**kw)
    if 'dataset' in data:data['dataset']=data.dataset.str.split('/').str[-1]
    return data
idx=df(ba,'Source_index.tsv',sep='\t')
extra=pd.read_csv(base/'source_data/Source_index_extra.tsv',sep='\t',dtype=str,keep_default_na=False)
extra.insert(2,'Source',['additional_'+str(j+1) for j in range(len(extra))])
idx=pd.concat([idx,extra],ignore_index=True)
assert len(idx)==105 and idx.shape[1]==6
records=[]
for note,method,no,rel,lines,digest in idx.itertuples(index=False,name=None):
    lo,hi=map(int,re.findall(r'\d+',lines))
    state='outside local archive'
    if B.is_dir():
        content=(B/rel).read_bytes()
        assert sha(content)==digest and 1<=lo<=hi<=len(content.splitlines()),rel
        state='SHA256 and range pass'
    records.append(dict(note=note,method=method,source=no,relative_file=rel,lines=lines,status=state))
write('01_sources',records)
wb=openpyxl.load_workbook(P/'Supplementary Tables.xlsx',read_only=True,data_only=True)
def sheet(i):
    values=wb.worksheets[i].iter_rows(min_row=4,values_only=True)
    head=next(values)
    return pd.DataFrame(list(values),columns=head).dropna(how='all')
counts=[]
wbf=openpyxl.load_workbook(P/'Supplementary Tables.xlsx',read_only=True)
for w,u in zip(wbf,wb):
    nf=nb=0
    for cells,cache in zip(w.rows,u.rows):
        for c,v in zip(cells,cache):
            assert v.data_type!='e',(w.title,c.coordinate)
            if c.data_type=='f':
                nf+=1
                if v.value is None:
                    assert w.title=='S7_Decisions' and c.column==11 and cache[4].value==0 and '""' in c.value
                    nb+=1
    counts.append(dict(sheet=w.title,formulas_with_cached_values=nf,intentional_blank=nb))
write('02_workbook',counts)
cat=sheet(1)
assert cat.iloc[:,:2].values.tolist()==idx.iloc[:,:2].drop_duplicates().values.tolist()
assert list(cat.iloc[:,2])==list(range(1,28))
print('sources, distinct files, methods, formulas:',len(idx),idx.iloc[:,3].nunique(),len(cat),sum(i['formulas_with_cached_values'] for i in counts))
def check(tab,labels,**kw):
    filt=np.ones(len(tab),dtype=bool)
    for k,x in labels.items():filt&=tab[k].eq(x)
    r=tab.loc[filt]
    assert len(r)==1,labels
    for k,x in kw.items():assert np.isclose(float(r.iloc[0][k]),x,rtol=0,atol=1e-8),(labels,k,r.iloc[0][k],x)
s4,s7,s8,s11,s14=(sheet(i) for i in (4,7,8,11,14))
idcols=['dataset','cell_id']
def index(d):return d.set_index(idcols,verify_integrity=True).sort_index()
a=index(df(figz[2],'/cells.csv.gz'))
b=index(df(figz[3],'/cells.csv.gz'))
c=index(df(figz[4],'paired_candidate_sets.csv.gz'))
d=df(figz[5],'/cell_level_audit.csv.gz')
d=d[d.dataset!='Pancreatic'].copy()
h=df(figz[6],'/cells.csv.gz')
r=index(df(ba,'refpanel/matched_native_predictions.csv.gz'))
assert b.index.equals(c.index) and b.index.equals(r.index)
assert b.fold.equals(c.fold) and b.truth.equals(c.truth) and b.truth.equals(r.true_label)
assert b.fold.equals(r.fold) and b.scanvi.equals(r.scANVI_prediction)
assert b.loc[a.index].truth.equals(a.truth) and a.actinn.equals(r.loc[a.index].ACTINN_prediction) and a.fold.equals(b.loc[a.index].fold)
refaudit=df(ba,'refpanel/fold_reference_identity_audit.csv')
assert len(refaudit)==90 and refaudit[['exact_test_ID_manifest_match','exact_reference_ID_and_label_match','reference_test_disjoint']].eq("True").all().all()
assert refaudit.groupby(['dataset','fold']).reference_ID_label_sha256.nunique().eq(1).all()
maudit=df(ba,'markerpanel/marker_membership_checks.csv')
assert len(maudit)==135 and maudit.pairs_exactly_equal.eq('True').all()
def score(y,p):
    n=y.value_counts()
    m=p.value_counts().reindex(n.index,fill_value=0)
    t=y[y==p].value_counts().reindex(n.index,fill_value=0)
    return {'N':len(y),'K':len(n),'Correct':int(t.sum()),'Accuracy':t.sum()/len(y),
            'Macro-F1':(2*t/(m+n)).mean(),'Balanced accuracy':(t/n).mean(),'undefined_precision':','.join(m[m==0].index)}
refs=[]
for ds,f in r.groupby(level=0):
    for met in ('ACTINN','scANVI'):
        z=score(f.true_label,f[met+'_prediction'])
        check(s4,dict(Dataset=ds,Method=met),**{k:x for k,x in z.items() if k!='undefined_precision'})
        refs.append(dict(dataset=ds,method=met,**z))
write('03_reference_S4',refs)
dif=pd.DataFrame(refs).pivot(index='dataset',columns='method',values='Macro-F1')
dif=dif.scANVI-dif.ACTINN
print("scANVI minus ACTINN",dif.mean(),dif.drop(['Baron','Baron_mouse']).mean(),dif.drop(['Darmanis','PANCREAS']).mean())
votes=[]
for ds,f in a.groupby(level=0):
    t=pd.crosstab(f.cluster,f.truth)
    assert f.groupby('cluster').vote.nunique().max()==1
    w=t/t.sum()
    opt=t.max(axis=1).sum()
    ub=w.max(axis=1).mean()*len(w)/t.shape[1]
    cond=w.where(t.eq(t.max(axis=1),axis=0)).max(axis=1).sum()/t.shape[1]
    scores=[score(f.truth,f[k]) for k in ['actinn','raw','vote']]
    x,y,v=[f.truth==f[k] for k in ['actinn','raw','vote']]
    z=dict(N=len(f),Clusters=len(t),Rescued=sum(~y&v),Lost=sum(y&~v),
           **{'Raw macro-F1':scores[1]['Macro-F1'],'Voted macro-F1':scores[2]['Macro-F1'],
              'Accuracy ceiling':opt/len(f),'Partition errors':len(f)-opt,'Choice errors':opt-v.sum(),
              'BA ceiling':ub,'BA at max accuracy':cond,'Raw BA':scores[1]['Balanced accuracy'],'Voted BA':scores[2]['Balanced accuracy']})
    check(s11,dict(Dataset=ds),**z)
    votes.append(dict(dataset=ds,**z,raw_correct=y.sum(),vote_correct=v.sum(),reference_types=t.shape[1],
        both_correct=sum(x&y),ACTINN_only=sum(x&~y),CellTypist_only=sum(y&~x),both_wrong=sum(~x&~y),
        same_wrong=sum(~x&~y&(f.actinn==f.raw)),ACTINN_undefined=scores[0]['undefined_precision'],CellTypist_undefined=scores[1]['undefined_precision']))
write('04_Fig2_S11',votes)
print('Fig2',pd.DataFrame(votes).sum(numeric_only=True).to_dict())
print('precision',[(u['dataset'],u['ACTINN_undefined'],u['CellTypist_undefined']) for u in votes if u['ACTINN_undefined'] or u['CellTypist_undefined']])

i=b.loc['IFNB']
ca=i.scanvi.eq('CD16 Mono')
cb=i.scsorter.eq('CD16 Mono')
is14=i.truth.eq('CD14 Mono')
print('Fig3b 14ref,16call:',sum(is14&ca),sum(ca),sum(is14&cb),sum(cb),sum(is14&cb&i.scanvi.eq('CD14 Mono')))
p=b.loc['PANCREAS']
q=df(figz[3],'pancreas_counts.csv').set_index('cell_id')[['Ins2','Iapp']].astype(int)
cohorts={'RNA_627':q}
if B.is_dir():
    from scipy.io import mmread
    # Independent reconstruction with the same byte-level verification as rank_check.py
    hist=next(B.glob('02*/scCATCH/results/historical_formal99/sccatch_batch_formal_99_20260930_120511.tar.gz'))
    with tarfile.open(hist) as tar:
        def readnm(n):return tar.extractfile('batch_formal_99/real/scDesign3/data/1.0/PANCREAS/adapter/'+n).read()
        genes=readnm('genes.tsv').decode().splitlines()
        ids=readnm('cells.tsv').decode().splitlines()
        mat=mmread(io.BytesIO(gzip.decompress(readnm('expression_gene_by_cell.mtx.gz')))).tocsc()
    data=np.expm1(mat.data)
    raw=data/np.repeat(np.minimum.reduceat(data,mat.indptr[:-1]),np.diff(mat.indptr))
    assert np.max(abs(raw-raw.round()))<1e-6
    mat.data[:]=raw.round()
    raw=mat.toarray().astype(int)
    digest=hashlib.sha256(('"'+'","'.join(['']+ids)+'"\n').encode())
    for g,row in zip(genes,raw):digest.update(('"'+g+'",'+','.join(map(str,row.tolist()))+'\n').encode())
    assert digest.hexdigest()=='beb62e68e88f5d85836f50c93fcc01d49f7c7c58337ae2ce1c76d61e06cf495f'
    full=pd.DataFrame(raw,index=genes,columns=ids).T[q.columns]
    assert full.loc[q.index].equals(q) and set(p.index)==set(full.index)
    cohorts['audit_only_full_2087']=full
flo=[]
for label,ex in cohorts.items():
    f=p.loc[ex.index]
    for k,mask in [('shared',(f.scanvi=='Beta')&(f.scsorter=='Beta')),('scSorter_only',(f.scanvi!='Beta')&(f.scsorter=='Beta'))]:
        flo.append(dict(cohort=label,beta_calls=k,n=sum(mask),pre=sum(mask&(f.truth=='Pre-endocrine')),Ins2_detected=sum(ex.Ins2[mask]>0),Iapp_detected=sum(ex.Iapp[mask]>0)))
write('05_Fig3_expression',flo)
print('Fig3c',flo)
def toset(s):return tuple(sorted(s.split(';'))) if s else ()
c['AUCell']=c.aucell.map(toset)
c['scGate']=c.scgate.map(toset)
c['scSorter']=b.scsorter.map(lambda s:(s,))
dec=[]
for ds,f in c.groupby(level=0):
    for m in ('scSorter','AUCell','scGate'):
        lens=f[m].map(len)
        one=f[m].map(lambda v:v[0] if len(v)==1 else '')
        good=one==f.truth
        z=score(f.truth,one)
        vals={'N':len(f),'Unique':sum(lens==1),'Correct unique':sum(good),'Multiple':sum(lens>1),'None':sum(lens==0),
            'Coverage':(lens==1).mean(),'Yield':good.mean(),'Macro-F1':z['Macro-F1'],'Balanced accuracy':z['Balanced accuracy']}
        if sum(lens==1):vals['Covered accuracy']=sum(good)/sum(lens==1)
        check(s7,dict(Dataset=ds,Method=m),**vals)
        contain=sum(y in active for y,active in zip(f.truth,f[m]))
        exp=0
        for _,sub in f.groupby('fold'):
            rel=sub.truth.value_counts(normalize=True).to_dict()
            exp+=sum(rel.get(k,0) for v in sub[m] for k in v)
        if m!='scSorter':
            check(s8,dict(Dataset=ds,Method=m),Contained=contain,Observed=contain/len(f),Expected=exp/len(f))
        dec.append(dict(dataset=ds,method=m,**vals,patterns=f[m].nunique(),contained=contain,H=contain/len(f),H0=exp/len(f)))
write('06_Fig4_S7_S8',dec)
print(pd.DataFrame(dec).groupby('method')[['Unique','Correct unique','Multiple','None']].sum())
print('Fig4b',[(m,sum(('gamma' in z) and y=='gamma' for z,y in zip(f[m],f.truth)),sum(f[m].map(lambda z:z==('gamma',))&(f.truth=='gamma'))) for f in [c.loc['Baron']] for m in ['AUCell','scGate']])
def oracle(f,group,truth='reference_category'):
    return int(pd.crosstab(f[group],f[truth]).max(axis=1).sum())
names=[]
dics={m:index(f) for m,f in d.groupby('method')}
for m,f in dics.items():
    assert f.reference_category.equals(b.truth)
    for ds,sub in f.groupby(level=0):
        assert sub.groupby('input_cluster').raw_emitted_name.nunique().max()==1
        u=oracle(sub,'input_cluster')
        v=oracle(sub,'raw_emitted_name')
        assert u>=v
        vals={'N':len(sub),'Clusters':sub.input_cluster.nunique(),'Distinct names':sub.raw_emitted_name.nunique(),
              'Cluster max count':u,'Name max count':v,'Cluster bound':u/len(sub),'Name bound':v/len(sub)}
        check(s14,dict(Dataset=ds,Method=m),**vals)
        names.append(dict(dataset=ds,method=m,**vals,lost_attainable=u-v))
write('07_Fig5_S14',names)
g=dics['GPTCelltype'].loc['IFNB']
f=g[g.raw_emitted_name=='Monocytes  ']
aic=dics['AICellType'].loc['IFNB']
print('Fig5c',len(f),oracle(f,'input_cluster'),oracle(f,'raw_emitted_name'),aic.loc[aic.input_cluster=='1'].reference_category.value_counts().to_dict())
marks=df(figz[5],'paired_marker_audit.csv')
print('ordered and unordered matches',len(marks),sum(marks.aic_marker_genes==marks.gpt_marker_genes),sum(set(v.split('|'))==set(w.split('|')) for v,w in zip(marks.aic_marker_genes,marks.gpt_marker_genes)))
def decode(x):
    v=json.loads(x)
    return tuple(sorted(v)) if isinstance(v,list) else v
sources={'ACTINN':a.actinn,'CellTypist':a.raw,'scANVI':b.scanvi,'scSorter':b.scsorter,'AUCell':c.AUCell,'scGate':c.scGate,**{m:f.raw_emitted_name for m,f in dics.items()}}
wide=a[['truth']].copy()
for m,t in h.groupby('method'):
    sub=index(t)
    assert sub.reference.equals(a.truth)
    actual=sub.state_json.map(decode)
    expect=sources[m].loc[a.index]
    assert actual.equals(expect),(m,actual[actual!=expect].iloc[0],expect[actual!=expect].iloc[0])
    if m in dics:
        assert sub.input_cluster.equals(dics[m].loc[a.index].input_cluster)
    wide[m]=actual
assert len(h)==54280 and len(wide)==6785 and len(sources)==8
def pairs(n):return int(n*(n-1)//2)
def pooled(v):return sum(pairs(n) for n in Counter(v).values())
def joint(x,y):return pooled(zip(x,y))
def ari(x,y):return adjusted_rand_score(pd.factorize(x)[0],pd.factorize(y)[0])
pair=df(figz[6],'A_pairwise_by_dataset.csv',None)
bb=df(figz[6],'B_method_reference.csv',None)
cc=df(figz[6],'C_dataset_pairs.csv',None)
dd=df(figz[6],'D_matrices.csv',None)
pairrows=[]
for v in pair.itertuples():
    f=wide.loc[v.dataset]
    x,y=f[v.method_1],f[v.method_2]
    rxy=ari(x,y)
    kk=joint(x,y)
    assert np.isclose(rxy,v.ari,rtol=0,atol=1e-12) and kk==v.grouped_by_both
    assert pooled(x)-kk==v.grouped_only_by_1 and pooled(y)-kk==v.grouped_only_by_2 and pairs(len(f))-pooled(x)-pooled(y)+kk==v.separated_by_both
    pairrows.append(dict(dataset=v.dataset,method1=v.method_1,method2=v.method_2,ari=rxy,delta=rxy-v.ari))
write('08_Fig6a_pair_ARI',pairrows)
one=[]
for ds,f in wide.groupby(level=0):
    for m in sources:
        x,y=f.truth,f[m]
        rt=ari(x,y)
        kk=joint(x,y)
        mm=pooled(y)-kk
        same=pooled(x)
        diff=pairs(len(f))-same
        check(bb,dict(dataset=ds,method=m),adjusted_rand_index=rt,n_output_patterns=y.nunique(),n_reference_classes=x.nunique(),n_cells=len(f))
        check(cc,dict(dataset=ds,method=m),same_pairs=same,kept=kk,different_pairs=diff,merged=mm,separated=diff-mm,retention=kk/same,separation=1-mm/diff)
        one.append(dict(dataset=ds,method=m,ref_ARI=rt,patterns=y.nunique(),kept=kk,same=same,merged=mm,different=diff,retention=kk/same,separation=1-mm/diff))
write('09_Fig6bc_reference',one)
f=wide.loc['IFNB']
x=f[f.truth=='CD14 Mono'];y=f[f.truth=='CD16 Mono']
def cross(x,y):
    a,b=Counter(x),Counter(y)
    return sum(a[k]*b[k] for k in a)
N=len(x)*len(y)
for v in dd.itertuples():
    same=cross(x[v.row],y[v.row])
    together=cross(zip(x[v.row],x[v.column]),zip(y[v.row],y[v.column]))
    assert v.cross_pairs==N and v.same_in_row==same and v.same_in_both==together and v.same_in_row_only==same-together
    assert abs(v.d1_pct_of_all-100*(same-together)/N)<1e-10
def reduced(z):return ('CD14 Mono' in z,'CD16 Mono' in z)
focus=[]
for m in sources:
    xx,yy=x[m],y[m]
    for rule in ['full','focal_display'] if m=='AUCell' else ['full']:
        if rule=='focal_display':xx,yy=xx.map(reduced),yy.map(reduced)
        combined=cross(xx,yy)
        focus.append(dict(method=m,rule=rule,n14=len(xx),n16=len(yy),distinct=len(set(xx)|set(yy)),pairs=N,same=combined,different=N-combined,separation=1-combined/N))
write('10_Fig6d_monocytes',focus)
print('Fig6d',[(j['method'],j['distinct'],j['same'],round(j['separation'],5)) for j in focus])
print('Fig6a within group',pair[pair.same_class].groupby(['method_1','method_2']).ari.agg(['mean','min','max',lambda x:sum(x==1)]))

# The saved modal labels resolve prediction ties. Modal reference ties are a separate quantity.
ties=[]
for (dset,cl),g in a.groupby(['dataset','cluster']):
    rr=g.raw.value_counts()
    tt=g.truth.value_counts()
    modes=sorted(rr.index[rr==rr.max()])
    voted=g.vote.iloc[0]
    assert voted in modes and g.vote.nunique()==1
    ties.append(dict(dataset=dset,cluster=cl,n=len(g),prediction_modes=len(modes),
                     reference_modes=sum(tt==tt.max()),first_sorted=voted==modes[0]))
write('11_vote_ties',ties)
tmp=pd.DataFrame(ties)
print('tied clusters, cells, all lexical first, truth ties',sum(tmp.prediction_modes>1),tmp.n[tmp.prediction_modes>1].sum(),tmp.first_sorted.all(),sum(tmp.reference_modes>1))
# Confirm S1 from held-out statuses without treating all 'Multi' calls as a single label.
co=df(arc,'/outcomes.csv.gz')
gr=df(arc,'/training_grid.csv',None)
folds=df(arc,'/folds.csv',None)
assert len(gr)==360 and len(folds)==20
for v in folds.itertuples():
    rows=gr[(gr.dataset==v.dataset)&(gr.fold==v.fold)]
    chosen=rows[(rows.maxRank==v.selected_maxRank)&(rows.pos_thr==v.selected_threshold)]
    assert len(rows)==18 and len(chosen)==1 and chosen.macro_f1.max()==rows.macro_f1.max()
    o=co[(co.dataset==v.dataset)&(co.fold==str(v.fold))]
    assert len(o)==v.n_test and o['rank'].astype(int).eq(v.selected_maxRank).all() and o.threshold.astype(float).eq(v.selected_threshold).all()
o=index(co)
assert o.reference.equals(b.loc[o.index].truth) and o.fold.equals(b.loc[o.index].fold)
assert (o.matched.eq('True')==o.index.isin(a.index)).all()
assert (o.n_default_pure.astype(int)==c.loc[o.index].scGate.map(len)).all()
assert all(set(k)==set(f.reference) for ds,f in o.groupby(level=0) for k in c.loc[f.index].scGate.unique())
def aribounds(f):
    known=f[f.selected_status!='Multi']
    multi=f[f.selected_status=='Multi']
    p,t=pairs(len(f)),pooled(f.reference)
    s=pooled(known.selected_label)
    j=joint(known.reference,known.selected_label)
    u=pooled(multi.reference)
    v=pairs(len(multi))-u
    assert 0<t<p
    vals=[Fraction(2*(p*(j+x)-t*(s+x+y)),p*t+(p-2*t)*(s+x+y)) for x,y in product((0,u),(0,v))]
    return min(vals),max(vals)
bounds=df(arc,'/native_set_bounds.csv',None)
held=df(arc,'/heldout_scores.csv',None)
rec=[]
for cohort,data in [('Fig6',o[o.matched=='True']),('all_OOF',o)]:
    for ds,f in data.groupby(level=0):
        for fold,g in [('pooled',f),*f.groupby('fold')]:
            low,high=aribounds(g)
            z=score(g.reference,g.selected_label.where(g.selected_status=='Unique',''))
            key=dict(dataset=ds,cohort=cohort,arm='selected',fold=fold)
            n=(g.selected_status=='Unique').sum()
            check(bounds,key,ari_lower=float(low),ari_upper=float(high))
            kd=o.loc[ds].reference.nunique()
            fixed=z['Macro-F1']*z['K']/kd
            if fold=='pooled':assert z['K']==kd
            check(held,key,unique=n,n=len(g),correct=z['Correct'],macro_f1=fixed)
            rec.append(dict(**key,n=len(g),unique=n,correct=z['Correct'],macro_f1_archive=fixed,K_archive=kd,K_local=z['K'],macro_f1=z['Macro-F1'],ari_lower=float(low),ari_upper=float(high),
                        lower_display=math.floor(low*10000)/10000,upper_display=math.ceil(high*10000)/10000))
write('12_S1_selected_ARI',rec)
diag=pd.DataFrame(rec).rename(columns={'K_local':'K_observed','macro_f1':'macro_f1_observed','K_archive':'K_dataset','macro_f1_archive':'macro_f1_fixed'})
diag['fixed_minus_observed']=diag.macro_f1_fixed-diag.macro_f1_observed
diag['K_differs']=diag.K_dataset!=diag.K_observed
assert len(diag)==48 and sum(diag.K_differs)==5 and not diag.loc[diag.fold=='pooled','K_differs'].any()
write('selected_fold_denominators',diag[['dataset','cohort','fold','n','K_dataset','K_observed','macro_f1_fixed','macro_f1_observed','fixed_minus_observed','K_differs']])
print(pd.DataFrame(rec).query("fold=='pooled'")[['dataset','cohort','n','unique','macro_f1','lower_display','upper_display']].to_string(index=False))
rankonly=df(arc,'/batch_rank_only.csv.gz').set_index('cell_id',verify_integrity=True)
assert (rankonly.loc[o.loc['BATCH'].query("matched=='True'").index].status=='Unique').sum()==11
assert len(bounds)==108 and not bounds.duplicated(['dataset','cohort','arm','fold']).any()
for v in bounds.itertuples():
    sample=o.loc[v.dataset]
    if v.cohort=='Fig6':sample=sample[sample.matched=='True']
    if v.fold!='pooled':sample=sample[sample.fold==v.fold]
    assert len(sample)==v.n and pairs(len(sample))==v.pairs and pooled(sample.reference)==v.ref_same
    if v.arm=='default':
        limits=(Fraction(0),Fraction(0))
    else:
        if v.arm=='rank_only':
            assert v.dataset=='BATCH'
            sample=sample.assign(selected_label=rankonly.loc[sample.index].label,
                                 selected_status=rankonly.loc[sample.index].status)
        else:assert v.arm=='selected'
        limits=aribounds(sample)
    assert limits==(Fraction(v.ari_lower_fraction),Fraction(v.ari_upper_fraction))
    assert abs(math.floor(limits[0]*10000)/10000-v.lower_display)<1e-10
    assert abs(math.ceil(limits[1]*10000)/10000-v.upper_display)<1e-10
print('S1 exact rational endpoints and outward rounding verified',len(bounds))
print('Matched folds with K difference',[(v['dataset'],v['fold']) for v in rec if v['K_archive']!=v['K_local']])
m=o.loc['IFNB'].query("matched=='True'")
xx=m[m.reference=='CD14 Mono'].selected_label
yy=m[m.reference=='CD16 Mono'].selected_label
assert 'Multi' not in set(xx)|set(yy)
print('S1',Counter(xx),Counter(yy),N-cross(xx,yy),sum(xx=='')*sum(yy!='')+sum(yy=='')*sum(xx!=''))
# Independent calculation using stored midranks in the archive, no neighbourhood smoothing.
u=np.load(io.BytesIO(arc.read('scGate/inputs/rank_data.npz')),allow_pickle=False)
expected=df(arc,'/rank_check.csv',None)
rawlist=[]
for ds,records in co.groupby('dataset'):
    states=u[ds+'_classes']
    yref=[]
    blocks=[]
    for v in folds[folds.dataset==ds].itertuples():
        key=ds+'_'+str(v.fold)+'_'
        rank=u[key+'rank2'].astype(float)/2
        sizes=u[key+'lengths'].astype(int)
        byk=np.split(rank,np.cumsum(sizes)[:-1],axis=1)
        f=records[records.fold==str(v.fold)].set_index('cell_id').loc[u[key+'cell_id']]
        mask=(f.matched=='True').to_numpy()
        def raw_score(cap,arrays):
            return np.column_stack([np.maximum(cap-g,0).sum(axis=1)/(g.shape[1]*(cap-(g.shape[1]+1)/2)) for g in arrays])
        err=abs(raw_score(1000,byk)-u[key+'native'])
        assert err.max()<1e-12 and (abs(raw_score(1500,byk)-u[key+'native'])>1e-12).all()
        rawlist.append(dict(dataset=ds,fold=v.fold,n_scores=err.size,max_abs_err=err.max()))
        blocks.append((v.adapted_maxRank,[g[mask] for g in byk]))
        yref.extend(f.reference[mask])
    for request,rows in expected[expected.dataset==ds].groupby('maxRank'):
        scores=np.vstack([raw_score(r if request=='adaptive' else min(1000,int(request)),g) for r,g in blocks])
        for v in rows.itertuples():
            # Half-integer ranks and denominators; exact equality at the rational cutoff never passes.
            active=scores>v.threshold
            keys=active@(2**np.arange(len(states)))
            assert sum(active.sum(axis=1)==1)==v.n_unique and sum(active.sum(axis=1)==len(states))==v.n_all_active
            assert sum(active.sum(axis=1)==0)==v.n_none and len(set(keys))==v.patterns
            assert abs(adjusted_rand_score(yref,keys)-v.ari)<1e-10
write('13_S2_raw_validation',rawlist)
print('S2',sum(t['n_scores'] for t in rawlist),len(expected),max(t['max_abs_err'] for t in rawlist))
# Demonstrate the Python condition in the saved SCSA branch without executing imported code.
if B.is_dir():
    lines=next(B.glob('02*/SCSA/code/method/SCSA.py')).read_text(encoding='utf-8-sig').splitlines()
    for line in (811,813):
        assert lines[line-1].strip().endswith('.all:')
    M=np.array([[1.,2.,0.],[5.,3.,1.]])
    z=M@np.arange(1,4)
    sd=M.std(axis=1).reshape(-1,1)
    nz=np.count_nonzero(M,axis=1).reshape(-1,1)
    intended=z*np.log2(nz.ravel())*sd.ravel()
    if (sd.shape==np.ones_like(sd)).all:sd=[[1]]
    if (nz==np.ones_like(nz)).all:actual=z*np.array(sd).ravel()
    else:actual=z*np.log2(nz.ravel())*np.array(sd).ravel()
    assert np.array_equal(actual,z)
    print('SCSA local vs C08.3',actual,intended)
if B.is_dir():
    ccsv=next(B.glob('03*/AICellType/results/gpt-4o-2024-11-20/cluster_predictions.csv'))
    pre=pd.read_csv(ccsv,dtype=str,keep_default_na=False)
    sub=pre[pre.dataset_id.isin(d.dataset_id.unique())].copy()
    raw_names=d.query("method=='AICellType'").groupby(['dataset_id','input_cluster'],as_index=False).raw_emitted_name.first()
    dm=raw_names.merge(sub,left_on=['dataset_id','input_cluster'],right_on=['dataset_id','cluster'],validate='1:1')
    assert len(dm)==88 and dm.raw_emitted_name.eq(dm.predicted_label).all()
    assert (dm.prompt_row!=dm.cluster).all()
    print("AICellType row keys different from cluster ID",sum(dm.prompt_row!=dm.cluster),"of",len(dm))
    write('14_AICellType_keys',dm[['dataset_id','input_cluster','prompt_row','raw_emitted_name']])
# Cross-check the IFNB counterexample in Supplementary Note 2, Example 4.
assert len(aic[aic.input_cluster=='1'])==2198
assert (aic.loc[aic.input_cluster=='1'].raw_emitted_name=='Dendritic Cells').all()
assert (aic.loc[aic.input_cluster=='1'].reference_category=='DC').sum()==15
assert (aic.loc[aic.input_cluster=='1'].reference_category=='CD14 Mono').sum()==2144
assert [i['same'] for i in focus if i['method']=='AUCell']==[9886,47933]
assert [len(pair),len(bb),len(cc),len(dd)]==[224,64,64,56]
assert sum(x["formulas_with_cached_values"] for x in counts)==1937
assert sum(x["intentional_blank"] for x in counts)==6
print('Cross-figure matches: 54,280. Verified 224 pair ARIs, 64 reference ARIs, 64 pair totals and 56 directed matrix cells.')
print('All audit assertions passed.')
