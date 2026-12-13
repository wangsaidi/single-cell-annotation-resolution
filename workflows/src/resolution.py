"""Finite-sample reporting bounds and membership counts, recomputed from figure archives.
Pass the output directory to this script. Uses only the Python standard library.
"""
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as F
from zipfile import ZipFile
import gzip,io,csv,json

R=Path(__file__).resolve().parents[1]
import sys
D=Path(sys.argv[1]).resolve().parent/'checks'
D.mkdir(exist_ok=True)
labels=('CD14 Mono','CD16 Mono')
names=('ACTINN','CellTypist','scANVI','scSorter','AUCell','scGate','AICellType','GPTCelltype')
def data(i,suffix):
    with ZipFile(R/'source_data'/f'inputs_{i}.zip') as z:
        txt=z.read(next(f for f in z.namelist() if f.endswith(suffix)))
    if suffix.endswith('.gz'):txt=gzip.decompress(txt)
    return list(csv.DictReader(io.StringIO(txt.decode('utf-8-sig'))))
def save(file,rows):
    with (D/file).open('w',newline='',encoding='utf-8-sig') as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
def states(rows):
    b=defaultdict(Counter)
    for r in rows:
        s=json.loads(r['state_json'])
        if isinstance(s,list):s=tuple(sorted(set(s)))
        b[s][r['reference']]+=1
    return b
def bound(b):
    n=sum(b.values(),Counter())
    N=sum(n.values())
    K=len(n)
    right=sum(max(g.values()) for g in b.values())
    weighted=sum(max(F(v,n[k]) for k,v in g.items()) for g in b.values())/K
    both=all(max(F(v,n[k]) for k,v in g.items() if v==max(g.values()))==max(F(v,n[k]) for k,v in g.items()) for g in b.values())
    assert max(n.values())<=right<=N and F(1,K)<=weighted<=1
    return dict(N=N,K=K,states=len(b),states_with_one_cell=sum(sum(g.values())==1 for g in b.values()),
        max_matches=right,min_errors=N-right,accuracy_ceiling=f'{right/N:.10f}',balanced_ceiling=f'{float(weighted):.10f}',
        balanced_exact=str(weighted),joint_optimum=int(both))
def summarize():
    rows=data(6,'data/cells.csv.gz')
    grouped=defaultdict(list)
    for r in rows:grouped[r['dataset'].split('/')[-1],r['method']].append(r)
    assert len(grouped)==64 and len(rows)==6785*8
    allrows=[];focus=[];by_method={}
    for d in sorted(set(ds for ds,m in grouped)):
        keys=None
        for m in names:
            q=grouped[d,m]
            ids={(r['cell_id'],r['reference']) for r in q}
            assert len(q)==len(ids)==len(set(i[0] for i in ids)) and (keys is None or keys==ids)
            keys=ids
            a=bound(states(q))
            allrows.append(dict(dataset=d,method=m,**a))
            if d=='IFNB':
                assert len(q)==2800
                f=[r for r in q if r['reference'] in labels]
                assert Counter([r['reference'] for r in f])==dict(zip(labels,[847,235]))
                b=states(f);by_method[m]=b
                focus.append(dict(method=m,**bound(b)))
    assert [r['max_matches'] for r in focus]==[1071,1069,1065,847,947,847,1072,847]
    assert [r['states'] for r in focus]==[5,5,7,4,74,1,4,2]
    assert by_method['scSorter'][labels[1]]==dict(zip(labels,[465,234]))
    assert all(g[labels[0]]>g[labels[1]] for g in by_method['scSorter'].values())
    assert by_method['AICellType']['Dendritic Cells']==dict(zip(labels,[427,3]))
    save('16_all_partitions.csv',allrows)
    save('17_IFNB_relabelling.csv',focus)
    a=by_method['AUCell']
    groups=defaultdict(dict)
    fine=[]
    for s,g in sorted(a.items()):
        key=tuple(k for k in labels if k in s)
        groups[key][s]=g
        fine.append(dict(active_set=json.dumps(s,ensure_ascii=False),focal_set=json.dumps(key),n14=g[labels[0]],n16=g[labels[1]],
            unrestricted=max(g.values()),eligible=max((g[k] for k in key),default=0)))
    save('18_AUCell_states.csv',fine)
    contrast=[]
    for pattern,key in zip(['neither','CD14 only','CD16 only','both'],[(),labels[:1],labels[1:],labels]):
        b=groups[key]
        counts=sum(b.values(),Counter())
        finebest=sum(max(g.values()) for g in b.values())
        coarsebest=max(counts.values())
        restricted=sum(max((g[k] for k in key),default=0) for g in b.values())
        projected=max((counts[k] for k in key),default=0)
        assert finebest>=coarsebest>=projected and finebest>=restricted>=projected
        contrast.append(dict(pattern=pattern,n14=counts[labels[0]],n16=counts[labels[1]],states=len(b),
            full_free=finebest,projected_free=coarsebest,full_restricted=restricted,projected_restricted=projected))
    assert [r['full_free']-r['projected_free'] for r in contrast]==[0,0,38,0]
    assert [sum(r[k] for r in contrast) for k in ('full_free','projected_free','full_restricted','projected_restricted')]==[947,909,898,898]
    assert sum(sum(g.values()) for s,g in a.items() if len(s)==1)==163
    assert sum(g[s[0]] for s,g in a.items() if len(s)==1)==121
    assert sum(g[k] for s,g in a.items() for k in labels if k in s)==926
    assert sum(g[labels[0]]*g[labels[1]] for g in a.values())==9886
    assert sum(r['n14']*r['n16'] for r in contrast)==47933
    save('19_AUCell_projection.csv',contrast)
    print('64 output partitions and eight conditional subtype comparisons verified.')
def populations():
    x=[r for r in data(3,'data/cells.csv.gz') if r['dataset']=='IFNB']
    g=[r for r in data(4,'data/paired_candidate_sets.csv.gz') if r['dataset']=='Baron']
    assert len(x)==len({r['cell_id'] for r in x})==13999 and len(g)==len({r['cell_id'] for r in g})==8569
    result=[]
    for d,q,cat,m,field in [('IFNB',x,labels[1],'scANVI','scanvi'),('IFNB',x,labels[1],'scSorter','scsorter'),
                            ('human Baron',g,'gamma','AUCell','aucell'),('human Baron',g,'gamma','scGate','scgate')]:
        ref={r['cell_id'] for r in q if r['truth']==cat}
        called={r['cell_id'] for r in q if r[field]==cat}
        common=len(ref & called);missed=len(ref-called);other=len(called-ref)
        assert other-missed==len(called)-len(ref)
        result.append(dict(dataset=d,reference=cat,method=m,N=len(q),n_k=len(ref),m_k=len(called),t_k=common,
            other_types=other,missed=missed,net=other-missed,symmetric_difference=other+missed,
            recall=f'{common/len(ref):.10f}',precision=f'{common/len(called):.10f}' if called else 'undefined'))
    assert [(r['n_k'],r['m_k'],r['t_k'],r['net']) for r in result]==[(1044,1112,1030,68),(1044,3472,1042,2428),(255,352,70,97),(255,0,0,-255)]
    assert sum(r['aucell']=='gamma' and r['truth']=='beta' for r in g)==169
    assert sum(r['truth']=='gamma' and 'gamma' in r['aucell'].split(';') for r in g)==255
    save('20_population_membership.csv',result)
    y=data(3,'C_pancreas_common_coordinates_and_RNA.csv')
    assert len(y)==len({r['cell_id'] for r in y})==627
    assert all(r['scsorter']=='Beta' for r in y if r['scanvi']=='Beta')
    obs=[]
    for label,rows in [('shared_beta',[r for r in y if r['scanvi']=='Beta']),('scSorter_only_beta',[r for r in y if r['scanvi']!='Beta' and r['scsorter']=='Beta']),('all_scSorter_beta',[r for r in y if r['scsorter']=='Beta'])]:
        hit=sum(float(r['Ins2'])>0 for r in rows)
        obs.append(dict(group=label,rna_matched=len(rows),Ins2_detected=hit,fraction=f'{hit/len(rows):.10f}'))
    assert [(r['rna_matched'],r['Ins2_detected']) for r in obs]==[(165,108),(90,7),(255,115)]
    save('21_PANCREAS_Ins2.csv',obs)
    print('Four population decompositions and three expression summaries verified.')
if __name__=='__main__':
    assert __debug__
    summarize()
    populations()
