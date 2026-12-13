"""Cross-check metrics against independent sklearn implementations and inspect final PDFs."""
from pathlib import Path
import argparse, json, hashlib
import pandas as pd
import numpy as np
from sklearn.metrics import f1_score,adjusted_rand_score
from analyse import IN,OUT,ROOT,DS,read

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--tables-only',action='store_true')
args=parser.parse_args()
if not args.tables_only:
    import pymupdf as pdf

x=read('outcomes.csv.gz')
m=pd.read_csv(OUT/'selected_summary.csv')
assert len(x)==25022 and x.matched.sum()==5006
assert len(m)==8 and not m.duplicated(['dataset','cohort']).any()
paired=pd.read_csv(OUT/'default_vs_selected.csv').set_index(['dataset','cohort'],verify_integrity=True)
assert len(paired)==8
assert paired.default_ARI.eq(0).all() and paired.default_unique.eq(0).all() and paired.default_macro_f1.eq(0).all()
assert paired.rank_only_heldout_available.eq(paired.index.get_level_values('dataset')=='BATCH').all()
for row in m.itertuples():
    z=x[x.dataset.eq(row.dataset)]
    if row.cohort=='Fig6': z=z[z.matched]
    y=z.reference
    lab=z.selected_label
    assert len(y)==row.n
    f1=f1_score(y,lab,labels=sorted(set(y)),average='macro',zero_division=0)
    assert abs(f1-row.macro_f1)<1e-12
    assert y.eq(lab).sum()==row.correct
    assert z.selected_status.eq('Unique').sum()==row.unique
    record=paired.loc[(row.dataset,row.cohort)]
    assert record.n==row.n and record.selected_unique==row.unique and record.selected_correct==row.correct
    assert record.selected_multi==row.multi and record.selected_unassigned==row.unassigned
    assert record.selected_ARI_lower_outward_4dp==row.lower_display and record.selected_ARI_upper_outward_4dp==row.upper_display
    assert record.selected_rank_min==z['rank'].min() and record.selected_rank_max==z['rank'].max()
    assert z.threshold.eq(record.selected_threshold).all() and abs(record.selected_macro_f1-f1)<1e-12
    assert adjusted_rand_score(y,np.zeros(len(y)))==0
    # Endpoints enclose all refinements of the unknown Multi block.
    # The following are mathematical checks only. No imputation is reported.
    multi=z.selected_status.eq('Multi')
    for test in (lab,lab.mask(multi,'__test__'+y),lab.mask(multi,'__test__'+z.cell_id)):
        a=adjusted_rand_score(y,test)
        assert row.ari_lower-1e-12<=a<=row.ari_upper+1e-12
    assert 0<row.lower_display<=row.ari_lower<=row.ari_upper<=row.upper_display
mono=pd.read_csv(OUT/'IFNB_pair_counts.csv').set_index(['cohort','arm'],verify_integrity=True)
assert len(mono)==4
for cohort in ['Fig6','all_OOF']:
    t=x[x.dataset.eq('IFNB')]
    if cohort=='Fig6': t=t[t.matched]
    d=t[t.reference.eq('CD14 Mono')].selected_label.to_numpy()[:,None]
    e=t[t.reference.eq('CD16 Mono')].selected_label.to_numpy()[None,:]
    assert 'Multi' not in d and 'Multi' not in e
    first=mono.loc[(cohort,'default')]
    entry=mono.loc[(cohort,'selected')]
    assert first.cross_pairs==entry.cross_pairs==d.size*e.size and first.separated==0
    assert (d!=e).sum()==entry.separated and ((d!=e)&(d!='')&(e!='')).sum()==entry.separated_both_unique
    assert ((d=='')^(e=='')).sum()==entry.separated_one_unassigned
    assert ((d=='CD14 Mono')&(e=='CD16 Mono')).sum()==entry.both_correct
    if cohort=='Fig6':
        assert (entry.cross_pairs,entry.separated,entry.separated_both_unique,entry.both_correct)==(199045,191425,908,0)
hs=pd.read_csv(OUT/'heldout_scores.csv')
control=read('batch_rank_only.csv.gz')
for scope,total,uniques in [('Fig6',1256,11),('all_OOF',6276,64)]:
    tags=x[x.dataset.eq('BATCH')]
    if scope=='Fig6':tags=tags[tags.matched]
    joined=tags.merge(control,on=['cell_id','fold'],validate='1:1')
    assert len(joined)==total and joined.status.eq('Unique').sum()==uniques
    stored=hs[(hs.cohort==scope)&(hs.arm=='rank_only')&(hs.fold=='pooled')]
    assert len(stored)==1 and stored['unique'].iat[0]==uniques
    assert abs(f1_score(joined.reference,joined.label,labels=sorted(set(joined.reference)),average='macro',
                        zero_division=0)-stored.macro_f1.iat[0])<1e-12
for key,grp in hs.groupby(['dataset','arm','cohort']):
    counts=['n','unique','multi','unassigned','correct','wrong']
    assert len(grp)==6 and grp[grp.fold=='pooled'][counts].iloc[0].equals(grp[grp.fold!='pooled'][counts].sum())
rk=pd.read_csv(OUT/'rank_check.csv',dtype={'maxRank':str})
for ds in DS:
    def block(r):return rk[(rk.maxRank==str(r))&(rk.dataset==ds)].drop(columns='maxRank').reset_index(drop=True)
    pd.testing.assert_frame_equal(block(1000),block(1500))
assert len(rk)==504 and np.allclose(rk['unique']+rk.multi+rk.none,1)
assert (rk.all_active<=rk.multi).all()
for col in ['unique','multi','none','overall_correct','all_active']:
    assert np.allclose(rk[col]*rk.n,rk['n_'+col],rtol=0,atol=1e-9)
assert (rk.n_overall_correct<=rk.n_unique).all()
grid=pd.read_csv(OUT/'training_grid_verified.csv')
assert len(grid)==360 and grid.selected.sum()==20
assert grid.query("rule=='fixed' and pos_thr==0.2").multi_rate.eq(1).all()
audit={'training_conditions_by_fold':len(grid),'unsmoothed_conditions':len(rk),
       'full_oof_cells':len(x),'matched_cells':int(x.matched.sum()),
       'counts_verified_against_marker_panel':list(json.loads((IN/'rank_provenance.json').read_text(encoding='utf8'))['verified_count_csv_sha256']),
       'verified_oof_pre_smoothing_scores':int(pd.read_csv(OUT/'rank_validation.csv').scores.sum()),
       'sklearn_f1_and_bounds_tests':'passed','monocyte_direct_pair_check':'passed',
       'batch_rank_only_check':'passed','fold_count_checks':'passed',
       'table_sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(OUT.glob('*.csv'))}}
documents=[] if args.tables_only else [('scGate_native',1),('scGate_rank_diagnostic',1)]
for file,n in documents:
    with pdf.open(ROOT/(file+'.pdf')) as doc:
        assert len(doc)==n
        for page in doc:
            assert not page.get_images() and len(page.get_text())>150
            for block in page.get_text('blocks'):
                assert page.rect.contains(pdf.Rect(block[:4]))
        if n==1:
            assert 'BATCH' in page.get_text() and 'IFNB' in page.get_text()
            assert all(x in page.get_text() for x in DS)
            assert abs(page.rect.width*25.4/72-183)<.05
            sizes=[s['size'] for b in page.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']]
            assert min(sizes)>5.0
            audit[file]={'width_mm':183,'height_mm':round(page.rect.height*25.4/72,2),'min_points':round(min(sizes),2)}
src=ROOT.parent/'figures/Figure_6.pdf'
if src.is_file():
    assert hashlib.sha256(src.read_bytes()).hexdigest()=='c036d1d48574728155da315266d5096037860767b18dc528fde5c8248f57f92f'
    print('Figure 6 PDF checksum unchanged.')
(ROOT/('verification_tables.json' if args.tables_only else 'verification.json')).write_text(json.dumps(audit,indent=2),encoding='utf8')
print('Cross-checks passed for both cohorts, all fold counts, BATCH rank-only controls and monocyte pairs.',
      'PDF pages checked:',sum(n for file,n in documents))
