"""Read only the archived benchmark. Recreate the portable inputs for analyse.py."""
from pathlib import Path
from zipfile import ZipFile
import json, gzip, hashlib, io, sys
import numpy as np
import pandas as pd

if not __debug__:
    raise RuntimeError('Validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.')
HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE.parent
SG = next((ROOT/'benchmark/benchmark').glob('02*/scGate'))
OUT = HERE/'inputs'
OUT.mkdir(exist_ok=True)
names = dict(BATCH='d036_375160bb',IFNB='d039_095be465',MARROW='d040_4560637d',PANCREAS='d044_6cd55c14')
sha = lambda s: hashlib.sha256(s).hexdigest()
archive = ZipFile(SG/'results/archived_files.zip')
index = pd.read_csv(SG/'file_index.tsv.gz',sep='\t',keep_default_na=False)
idx = index[index.stored_file.eq('results/archived_files.zip')].set_index('archive_member')
audit = {}
def fetch(f):
    obj = archive.read(f)
    h = sha(obj)
    assert h == idx.loc[f,'sha256'], f
    audit[f]=h
    return obj
def js(f): return json.loads(fetch(f))
def csv(f):
    d=fetch(f)
    if f.endswith('.gz'): d=gzip.decompress(d)
    return pd.read_csv(io.BytesIO(d),keep_default_na=False,dtype={'cell_id':str})
def datafile(f):
    arcname,part=f.split('!/')
    with ZipFile(HERE.parent/'source_data'/arcname) as z:d=z.read(part)
    audit[f]=sha(d)
    return pd.read_csv(io.BytesIO(gzip.decompress(d)),keep_default_na=False,dtype={'cell_id':str})

base=datafile('baseline_records.zip!/analysis/markerpanel/matched_native_predictions.csv.gz')
match=datafile('inputs_6.zip!/data/cells.csv.gz')
for f in ['code/calibrated99/run_dataset.R','code/calibrated99/protocol.md','code/diagnostic4/run_contrasts.R','code/diagnostic4/run_thresholds.R']:
    audit[f]=sha((SG/f).read_bytes())
    assert audit[f]==index.set_index('logical_path').loc[f,'sha256']
audit['figures/Figure_6.pdf']=sha((HERE.parent/'figures/Figure_6.pdf').read_bytes())
verification=js('calibrated99/verification_99.json')
assert verification['test_labels_not_used_for_selection']
grid,folds,cells,control=[],[],[],[]
for ds,key in names.items():
    d=f'default99/datasets/{key}/'
    c=f'calibrated99/datasets/{key}/'
    info=js(d+'dataset_summary.json')
    name=info['dataset']
    assert name.endswith('/'+ds) and info['features']==1000 and info['multi_cells']==info['cells']
    classes=csv(d+'class_catalogue.csv')
    assert classes.equals(csv(c+'class_catalogue.csv'))
    ref=base[base.dataset.eq(name)&base.method.eq('scGate')].set_index('cell_id',verify_integrity=True)
    cohort=match[match.dataset.eq(name)&match.method.eq('scGate')].set_index('cell_id',verify_integrity=True)
    assert classes.model_id.is_unique and classes.cell_type.is_unique
    assert set(ref.true_label)==set(classes.cell_type)
    assert (ref.loc[cohort.index,'true_label']==cohort.reference).all()
    assert set(cohort.kind)=={'set'} and all(sorted(json.loads(t))==sorted(classes.cell_type) for t in cohort.state_json.unique())
    assert len(ref)==info['cells'] and (ref.n_active==len(classes)).all()
    def ordered(table):
        assert set(table.cell_id)==set(ref.index)
        result=table.set_index('cell_id',verify_integrity=True).loc[ref.index]
        assert result.marker_fold.eq(ref.test_fold).all()
        return result
    md=ordered(csv(d+'native_metadata_oof.csv.gz'))
    gates=md.filter(regex='^is[.]pure_')
    assert set(gates.columns)=={'is.pure_'+k for k in classes.model_id}
    assert gates.shape[1]==len(classes) and (gates=='Pure').all().all() and (md.scGate_multi=='Multi').all()
    de=ordered(csv(c+'default_predictions.csv.gz'))
    assert de.call_status.eq('Multi').all() and de.run_status.eq('COMPUTED').all()
    y=ordered(csv(c+'calibrated_predictions.csv.gz'))
    assert y.run_status.eq('COMPUTED_CALIBRATED').all()
    assert set(y.call_status)=={'Unique','Multi','Unassigned'}
    assert (y.loc[y.call_status.eq('Multi'),'predicted_label']=='Multi').all()
    assert y.loc[y.call_status.eq('Unassigned'),'predicted_label'].eq('').all()
    assert y.loc[y.call_status.eq('Unique'),'predicted_label'].isin(classes.cell_type).all()
    unique=y[y.call_status.eq('Unique')]
    assert unique.native_model_call.map(classes.set_index('model_id').cell_type).eq(unique.predicted_label).all()
    tab=pd.DataFrame(dict(dataset=ds,fold=ref.test_fold,reference=ref.true_label,matched=ref.index.isin(cohort.index),
                n_default_pure=gates.eq('Pure').sum(axis=1),selected_status=y.call_status,selected_label=y.predicted_label,
                rank=y.selected_maxRank,threshold=y.selected_pos_thr))
    cells.append(tab.reset_index())
    for i in range(1,6):
        f=c+f'fold_{i}/'
        log=js(f+'fold_summary.json')
        ranks=js(f+'rank_settings.json')
        par=js(f+'frozen_parameter_selection.json')
        test=csv(f+'heldout_predictions.csv.gz')
        for suffix in ['rank_settings.json','frozen_parameter_selection.json','heldout_predictions.csv.gz']:
            assert audit[f+suffix]==log['files_sha256'][suffix]
        assert log['status']=='COMPLETED' and log['model_identical_to_original'] and log['baseline_native_calls_reproduced']
        assert log['final_native_gates_verified'] and not log['heldout_labels_used_for_selection']
        assert not (par['heldout_labels_used'] or par['marker_genes_changed'] or par['marker_structure_changed'])
        assert ranks['adapted_maxRank']==max(ranks['max_signature_length'],min(1000,round(ranks['training_detected_median'])))
        assert ranks['candidate_ranks']==[1500,ranks['adapted_maxRank']]
        s=tab[tab.fold==i]
        assert len(s)==log['target_cells']==par['test_cells']==ranks['test_cells']
        assert ranks['training_cells']==len(ref)-len(s)==par['training_cells']
        assert s['rank'].eq(par['selected_maxRank']).all() and s.threshold.eq(par['selected_pos_thr']).all()
        pd.testing.assert_frame_equal(test.set_index('cell_id').sort_index(),y.loc[s.index].sort_index(),check_dtype=False)
        metrics=par['candidate_metrics']
        assert len(metrics)==18 and {(a['maxRank'],round(10*a['pos_thr'])) for a in metrics}=={(r,j) for r in ranks['candidate_ranks'] for j in range(1,10)}
        for a in metrics:
            grid.append(dict(dataset=ds,fold=i,n_train=ranks['training_cells'],rule='fixed' if a['maxRank']==1500 else 'adaptive',**a))
        folds.append(dict(dataset=ds,fold=i,n_train=ranks['training_cells'],n_test=len(s),n_matched=int(s.matched.sum()),
            median_detected=ranks['training_detected_median'],adapted_maxRank=ranks['adapted_maxRank'],
            selected_maxRank=par['selected_maxRank'],selected_threshold=par['selected_pos_thr'],
            baseline_verified=log['baseline_native_calls_reproduced'],gates_verified=log['final_native_gates_verified'],
            heldout_labels_used=par['heldout_labels_used']))
        if ds=='BATCH':
            f=f'diagnostic4/datasets/{key}/fold_{i}/'
            assert js(f+'rank_settings.json')['adapted_maxRank']==ranks['adapted_maxRank']
            for tag in ['A_default','B_rank','C_calibrated_threshold']:
                q=csv(f+tag+'_predictions.csv.gz').set_index('cell_id',verify_integrity=True)
                assert set(q.index)==set(s.index) and q.marker_fold.eq(i).all()
                if tag=='A_default': assert q.call_status.eq('Multi').all()
                if tag=='C_calibrated_threshold':
                    assert q.call_status.equals(s.loc[q.index,'selected_status']) and q.predicted_label.equals(s.loc[q.index,'selected_label'])
                if tag=='B_rank':
                    control.append(pd.DataFrame(dict(cell_id=q.index,fold=i,adapted_maxRank=ranks['adapted_maxRank'],
                                        status=q.call_status.to_numpy(),label=q.predicted_label.to_numpy())))
for k,v in {'training_grid':pd.DataFrame(grid),'folds':pd.DataFrame(folds),'outcomes':pd.concat(cells),'batch_rank_only':pd.concat(control)}.items():
    large=k in ['outcomes','batch_rank_only']
    v.to_csv(OUT/(k+'.csv'+('.gz' if large else '')),index=False,lineterminator='\n',
             compression={'method':'gzip','mtime':0} if large else None)
pd.DataFrame(audit.items(),columns=['project_path_or_scGate_result_member','sha256']).to_csv(OUT/'provenance.csv',index=False,lineterminator='\n')
checks={name:sha((OUT/name).read_bytes()) for name in
        ['batch_rank_only.csv.gz','folds.csv','outcomes.csv.gz','provenance.csv','training_grid.csv']}
(OUT/'checksums.json').write_text(json.dumps(checks,indent=2),encoding='utf8')
print('Verified',len(audit),'files or members,',len(grid),'calibration rows and',sum(map(len,cells)),'cells.')
