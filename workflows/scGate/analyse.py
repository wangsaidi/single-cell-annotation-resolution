"""Read archived training metrics, reselect parameters, score their held-out predictions.
All comparisons are descriptive. Multi memberships are never imputed.
"""
from pathlib import Path
from itertools import product
from fractions import Fraction
import hashlib,json,math
import pandas as pd
import numpy as np

if not __debug__:
    raise RuntimeError('Run without -O or PYTHONOPTIMIZE. The benchmark requires validation checks.')

ROOT=Path(__file__).resolve().parent
IN=ROOT/'inputs'
OUT=ROOT/'source_data'
DS=('BATCH','IFNB','MARROW','PANCREAS')
OUT.mkdir(exist_ok=True)
def read(name):
    return pd.read_csv(IN/name,keep_default_na=False,dtype={'cell_id':str})
def save(rows,name):
    pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False,lineterminator='\n')
def pairs(x):
    return sum(int(n)*(int(n)-1)//2 for n in x)
def joint(d,cols):
    return pairs(d.groupby(cols).size())
def bounds(x,default):
    # Non-Multi cells have known output sets (empty or singleton).
    # Multi cells cannot match any non-Multi cell.
    N=pairs([len(x)])
    T=joint(x,'reference')
    known=x[x.status!='Multi']
    unknown=x[x.status=='Multi']
    S=joint(known,'label')
    C=joint(known,['reference','label'])
    U=joint(unknown,'reference')
    V=pairs([len(unknown)])-U
    def ari(u,v):
        return Fraction(2*(N*(C+u)-T*(S+u+v)),N*T+(N-2*T)*(S+u+v))
    assert N>T>0 and S>=C and S-C<=N-T and 0<=U<=T and 0<=V<=N-T
    # The native default is fully observed: every cell has every candidate.
    possible=[(U,V)] if default else list(product((0,U),(0,V)))
    vals=[ari(u,v) for u,v in possible]
    lo,hi=min(vals),max(vals)
    R=[(C+u)/T for u,v in possible]
    D=[1-(S-C+v)/(N-T) for u,v in possible]
    assert -1<=lo<=hi<=1
    return dict(pairs=N,ref_same=T,known_same_output=S,known_joint_same=C,
                multi_ref_same=U,multi_ref_different=V,
                ari_lower=float(lo),ari_upper=float(hi),ari_lower_fraction=str(lo),ari_upper_fraction=str(hi),
                lower_display=math.floor(lo*10000)/10000,upper_display=math.ceil(hi*10000)/10000,
                retention_lower=min(R),retention_upper=max(R),
                separation_lower=min(D),separation_upper=max(D))
def select():
    grid=read('training_grid.csv')
    fd=read('folds.csv')
    assert len(grid)==360 and len(fd)==20
    assert set(zip(fd.dataset,fd.fold))==set(product(DS,range(1,6)))
    assert fd.baseline_verified.all() and fd.gates_verified.all() and not fd.heldout_labels_used.any()
    assert not grid.duplicated(['dataset','fold','rule','pos_thr']).any()
    for col in ('macro_f1','unique_coverage','overall_correct_fraction'):
        assert grid[col].between(0,1).all()
    assert (grid.overall_correct_fraction<=grid.unique_coverage).all()
    grid['multi_rate']=grid.multi_cells/grid.n_train
    grid['unassigned_rate']=grid.unassigned_cells/grid.n_train
    assert np.allclose(grid.multi_rate+grid.unassigned_rate+grid.unique_coverage,1,atol=1e-10,rtol=0)
    grid['selected']=False
    contrasts=[]
    for t in fd.itertuples():
        s=grid[(grid.dataset==t.dataset)&(grid.fold==t.fold)]
        assert len(s)==18
        assert s.n_train.eq(t.n_train).all()
        assert set(zip(s.rule,s.pos_thr))==set(product(['fixed','adaptive'],[i/10 for i in range(1,10)]))
        assert s.maxRank.eq(s.rule.map({'fixed':1500,'adaptive':t.adapted_maxRank})).all()
        win=min((a for a in s.itertuples() if abs(a.macro_f1-s.macro_f1.max())<=1e-12),
                key=lambda a:(abs(a.pos_thr-.2),a.maxRank!=1500,a.pos_thr,a.maxRank))
        assert (win.maxRank,win.pos_thr)==(t.selected_maxRank,t.selected_threshold)
        grid.loc[win.Index,'selected']=True
        for tau in sorted(s.pos_thr.unique()):
            d=s[s.pos_thr==tau].set_index('rule')
            e=dict(dataset=t.dataset,fold=t.fold,threshold=tau,adapted_maxRank=t.adapted_maxRank)
            for metric in ['macro_f1','unique_coverage','overall_correct_fraction','multi_rate','unassigned_rate']:
                e[metric+'_fixed']=d.loc['fixed',metric]
                e[metric+'_adaptive']=d.loc['adaptive',metric]
                e[metric+'_rank_change']=d.loc['adaptive',metric]-d.loc['fixed',metric]
            contrasts.append(e)
    assert grid.selected.sum()==20
    save(contrasts,'paired_rank_contrasts_training')
    save(grid,'training_grid_verified')
    means=grid.groupby(['dataset','rule','pos_thr'],sort=False).agg(
        folds=('fold','size'),rank_min=('maxRank','min'),rank_max=('maxRank','max'),
        macro_f1=('macro_f1','mean'),min_f1=('macro_f1','min'),max_f1=('macro_f1','max'),
        unique=('unique_coverage','mean'),correct=('overall_correct_fraction','mean'),
        multi=('multi_rate','mean'),unassigned=('unassigned_rate','mean'),selected_folds=('selected','sum')).reset_index()
    assert means.folds.eq(5).all()
    save(means,'training_means')
    return fd
def evaluate():
    for f,h in json.loads((IN/'checksums.json').read_text()).items():
        assert hashlib.sha256((IN/f).read_bytes()).hexdigest()==h,f
    fd=select()
    data=read('outcomes.csv.gz')
    rank=read('batch_rank_only.csv.gz')
    assert len(data)==25022 and not data.duplicated(['dataset','cell_id']).any()
    assert data.matched.dtype==bool and data.matched.sum()==5006
    assert data.cell_id.ne('').all() and data.reference.ne('').all()
    checked=data.groupby(['dataset','fold']).agg(n_test=('cell_id','size'),n_matched=('matched','sum'))
    fields=['n_test','n_matched']
    pd.testing.assert_frame_equal(checked.sort_index(),fd.set_index(['dataset','fold'])[fields].sort_index(),check_dtype=False)
    assert fd.n_train.eq(fd.groupby('dataset').n_test.transform('sum')-fd.n_test).all()
    totals=[];types=[];intervals=[];mono=[];lookup=[];cx=[];pair_tab=[]
    def outcome(x,method,scope,fold='pooled'):
        K=sorted(data.loc[data.dataset.eq(x.dataset.iat[0]),'reference'].unique())
        ok=x.status.eq('Unique') & x.label.eq(x.reference)
        n=len(x)
        tag=dict(dataset=x.dataset.iat[0],cohort=scope,arm=method,fold=fold)
        n1=int(x.status.eq('Unique').sum()); nu=int(x.status.eq('Multi').sum()); n0=int(x.status.eq('Unassigned').sum())
        assert n1+nu+n0==n and (x.n_default_pure==len(K)).all()
        assert x.label.eq('').equals(x.status.eq('Unassigned'))
        assert x.label.eq('Multi').equals(x.status.eq('Multi'))
        assert x.loc[x.status=='Unique','label'].isin(K).all()
        scores=[]
        for k in K:
            r=x.reference.eq(k)
            p=x.status.eq('Unique')&x.label.eq(k)
            tp=int((r&p).sum()); fp=int(p.sum())-tp; fn=int(r.sum())-tp
            f1=2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else 0.
            scores.append(f1)
            types.append(dict(**tag,cell_type=k,n=int(r.sum()),tp=tp,fp=fp,fn=fn,
                    f1=f1,recall=tp/(tp+fn) if tp+fn else np.nan,unique_wrong=int((r&x.status.eq('Unique')&~ok).sum()),
                    multi=int((r&x.status.eq('Multi')).sum()),unassigned=int((r&x.status.eq('Unassigned')).sum())))
        if fold=='pooled':
            for (k,stat,lab),size in x.groupby(['reference','status','label']).size().items():
                cx.append(dict(**tag,reference=k,status=stat,output=lab,n=int(size)))
        scores=np.mean(scores)
        assert len(x.tau.unique())==1
        totals.append(dict(**tag,n=n,types=len(K),rank_min=x.r.min(),rank_max=x.r.max(),threshold=x.tau.iat[0],
                           unique=n1,multi=nu,unassigned=n0,correct=int(ok.sum()),wrong=n1-int(ok.sum()),
                           unique_coverage=n1/n,correct_fraction=ok.mean(),accuracy_when_unique=ok.sum()/n1 if n1 else np.nan,
                           macro_f1=scores))
        interval=bounds(x,method=='default')
        intervals.append(dict(**tag,n=n,**interval))
        if method=='default': assert interval['ari_lower']==interval['ari_upper']==0 and nu==n
        if method=='selected' and fold=='pooled':
            assert interval['ari_lower']>0
            lookup.append({**totals[-1],**interval})
        if tag['dataset']=='IFNB' and fold=='pooled':
            m=x[x.reference.isin(['CD14 Mono','CD16 Mono'])].copy()
            for k in ['CD14 Mono','CD16 Mono']:
                u=m[m.reference==k]
                mono.append(dict(**tag,cell_type=k,n=len(u),correct=int((u.label==k).sum()),
                    **{label:int((u.label==label).sum()) for label in ['CD14 Mono','CD16 Mono','DC']},
                    multi=int((u.status=='Multi').sum()),unassigned=int((u.status=='Unassigned').sum()),
                    other=int((u.status.eq('Unique')&~u.label.isin(['CD14 Mono','CD16 Mono','DC'])).sum())))
            # The two monocyte subtypes have no Multi calls after calibration.
            # Default Multi sets are known to be identical for all cells.
            if method=='default' or not m.status.eq('Multi').any():
                a,b=[m[m.reference==k] for k in ['CD14 Mono','CD16 Mono']]
                if scope=='Fig6': assert len(a)==847 and len(b)==235
                counts_a=a.label.value_counts();counts_b=b.label.value_counts()
                overlap=int(counts_a.mul(counts_b,fill_value=0).sum())
                N=len(a)*len(b)
                num_empty=int(a.status.eq('Unassigned').sum()*b.status.eq('Unassigned').sum())
                both=int(a.label.eq('CD14 Mono').sum()*b.label.eq('CD16 Mono').sum())
                both1=int(a.status.eq('Unique').sum()*b.status.eq('Unique').sum())
                sep1=both1-(overlap-num_empty) if method=='selected' else 0
                separated=N-overlap
                unassigned=int((a.status=='Unassigned').sum()*(b.status!='Unassigned').sum()
                             +(b.status=='Unassigned').sum()*(a.status!='Unassigned').sum())
                assert sep1+unassigned==separated and 0<=both<=sep1<=both1
                metrics=dict(cross_pairs=N,same_output=overlap,both_empty=num_empty,both_unique=both1,
                             separated=separated,separated_fraction=1-overlap/N,
                             separated_both_unique=sep1,both_correct=both)
                pair_tab.append(dict(**tag,CD14_n=len(a),CD16_n=len(b),**metrics,
                    separated_one_unassigned=unassigned,separated_both_unique_fraction=sep1/N,
                    both_correct_fraction=both/N))
                if scope=='Fig6':
                    for entry in mono[-2:]: entry.update(metrics)
    for ds in DS:
        allx=data[data.dataset==ds].copy()
        assignments=fd[fd.dataset==ds].set_index('fold')
        assert allx['rank'].eq(allx.fold.map(assignments.selected_maxRank)).all()
        assert allx.threshold.eq(allx.fold.map(assignments.selected_threshold)).all()
        arms={'default':allx.assign(status='Multi',label='Multi',r=1500,tau=.2),
              'selected':allx.assign(status=allx.selected_status,label=allx.selected_label,r=allx['rank'],tau=allx.threshold)}
        if ds=='BATCH':
            j=allx.merge(rank,on=['cell_id','fold'],validate='1:1')
            assert len(j)==len(allx)==len(rank) and j.adapted_maxRank.eq(j.fold.map(assignments.adapted_maxRank)).all()
            arms['rank_only']=j.assign(r=j.adapted_maxRank,tau=.2)
        for method,x in arms.items():
            for scope,y in [('Fig6',x[x.matched]),('all_OOF',x)]:
                outcome(y,method,scope)
                for i,s in y.groupby('fold'):outcome(s,method,scope,str(i))
    assert len(pair_tab)==4
    keys=['dataset','cohort','arm','fold','n']
    paired=pd.DataFrame(totals).merge(pd.DataFrame(intervals),on=keys,validate='1:1').query('fold=="pooled"')
    assert len(paired)==18
    summary=[]
    for (ds,scope),s in paired.groupby(['dataset','cohort'],sort=False):
        indexed=s.set_index('arm')
        start=indexed.loc['default']; final=indexed.loc['selected']
        assert start.n==final.n and start.ari_lower==start.ari_upper
        summary.append(dict(dataset=ds,cohort=scope,n=final.n,default_rank=start.rank_min,
            default_threshold=start.threshold,default_ARI=start.ari_lower,
            default_unique=start['unique'],default_macro_f1=start.macro_f1,
            selected_rank_min=final.rank_min,selected_rank_max=final.rank_max,selected_threshold=final.threshold,
            selected_unique=final['unique'],selected_multi=final.multi,selected_unassigned=final.unassigned,
            selected_correct=final.correct,selected_unique_coverage=final.unique_coverage,
            selected_correct_fraction=final.correct_fraction,selected_macro_f1=final.macro_f1,
            selected_ARI_lower_outward_4dp=final.lower_display,selected_ARI_upper_outward_4dp=final.upper_display,
            selection_change='threshold_only' if final.rank_min==final.rank_max==start.rank_min else 'rank_and_threshold',
            rank_only_heldout_available='rank_only' in indexed.index))
    for rows,f in [(summary,'default_vs_selected'),(pair_tab,'IFNB_pair_counts'),
                   (totals,'heldout_scores'),(types,'heldout_by_type'),(intervals,'native_set_bounds'),
                   (cx,'heldout_confusion_counts'),(mono,'IFNB_monocytes'),(lookup,'selected_summary')]:
        save(rows,f)
    a=pd.DataFrame(lookup)
    print(a[a.cohort=='Fig6'][['dataset','n','unique','correct','wrong','multi','unassigned','macro_f1','lower_display','upper_display']].to_string(index=False))
    print('Matched and full out-of-fold results verified.')
if __name__=='__main__':evaluate()
