"""Sensitivity of deterministic relabelling on already recorded outputs.

Run with Python 3.10+ and NumPy from the public repository:
    python check_transfer.py --staged <staging-directory> --out <local-directory>
Reads only the private archive's source_data/inputs_{2,3,4,5,6}.zip.
No access to expression, refitting, network requests or individual-level exports.
The held-out object is a calibration label, not a new biological sample.
"""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

METHODS = ['ACTINN','CellTypist','scANVI','scSorter','AUCell','scGate','AICellType','GPTCelltype']
REPS = 100
PREFIX = ('pbmc1_10x_v3_', 'pbmc2_10X_V2_')


def read(zroot, idx, member='data/cells.csv.gz'):
    with ZipFile(zroot / f'inputs_{idx}.zip') as z:
        raw = z.read(member)
    if member.endswith('.gz'):
        raw = gzip.decompress(raw)
    return csv.DictReader(io.StringIO(raw.decode('utf-8-sig')))


def key(row):
    return row['dataset'].rsplit('/', 1)[-1], row['cell_id']


def index(rows, keys=key):
    ans = {}
    for r in rows:
        k = keys(r)
        assert k not in ans
        ans[k] = r
    return ans


def verified(zroot):
    a = index(read(zroot,2))
    b = index(read(zroot,3))
    c = index(read(zroot,4,'data/paired_candidate_sets.csv.gz'))
    d = index(read(zroot,5,'data/cell_level_audit.csv.gz'),lambda v: (key(v),v['method']))
    assert 0 < len(a) <= len(b) == len(c)
    assert a.keys() <= b.keys() and a.keys() <= c.keys()
    for k in a:
        for t in (b,c):
            assert (a[k]['fold'],a[k]['truth']) == (t[k]['fold'],t[k]['truth'])
    records = defaultdict(lambda: defaultdict(dict))
    for v in read(zroot,6):
        k = key(v)
        ds,cid = k
        m = v['method']
        y = v['reference']
        assert k in a and a[k]['truth']==y and m in METHODS
        if m in METHODS[:2]:
            original = a[k]['actinn' if m=='ACTINN' else 'raw']
        elif m in METHODS[2:4]:
            original = b[k][m.lower()]
        elif m in METHODS[4:6]:
            original = sorted(filter(None,c[k][m.lower()].split(';')))
        else:
            assert d[k,m]['reference_category']==y
            assert d[k,m]['input_cluster']==v['input_cluster']
            original = d[k,m]['raw_emitted_name']
        assert json.loads(v['state_json'])==original
        rec = records[ds,int(a[k]['fold'])][cid]
        assert m not in rec
        rec[m]=(v['state_json'],y)
    assert records and sum(len(v) for v in records.values())==len(a)
    assert all(set(r)==set(METHODS) for bucket in records.values() for r in bucket.values())
    for ds in {k[0] for k in records}:
        assert {k[1] for k in records if k[0]==ds}==set(range(1,6))
    return records


def mode(cnt):
    # Ties resolved by the smallest UTF-8 name, using positive calibration counts only.
    best=max(cnt.values(),default=0)
    return min((k for k,v in cnt.items() if v==best),key=str.encode) if best else None


def loo(blocks, hist):
    """For every state, only the original modal type can still be correct on deletion.
    A tied top costs its entire maximum, as does a one-vote lead losing the new tie.
    A singleton has no remaining support. No other block can lose a match.
    """
    support=Counter()
    for c in blocks.values():
        support.update(c)
    assert sum(support.values())>1
    stats=Counter()
    for c in blocks.values():
        size=sum(c.values())
        top=max(c.values())
        tied=sum(v==top for v in c.values())
        below=sum(v==top-1 for v in c.values())
        preferred=''
        loss=0
        expected=Fraction(top)
        if size==1:
            stats['singleton_loss']+=1
            loss=1
            expected=Fraction(0)
        elif tied>1:
            stats['tied_loss']+=top
            loss=top
            expected=Fraction(0)
        elif below:
            preferred=int(c[min((k for k,v in c.items() if v>=top-1),key=str.encode)]==top)
            loss=(1-preferred)*top
            stats['one_vote_loss']+=loss
            expected=Fraction(top,below+1)
        hist[size,top,tied,below,preferred]+=1
        direct=fallback=0
        for y,n in c.items():
            cal = c-Counter({y:1})
            label = mode(cal)
            direct+=n*int(y==label)
            if label is None:
                label=mode(support-Counter({y:1}))
            fallback+=n*int(y==label)
        assert direct==top-loss
        stats.update(n=size,fold_ceiling=top,loo_matches=direct,
                     fallback_matches=fallback,random_tie_expected=expected)
    return stats


def halves(ds,fold,ids,cut=None):
    # Rank by SHA-256 on a JSON tuple. Take floor(n/2) for half splits,
    # or the observed size of pbmc1 in the current BATCH fold for size controls.
    # Splits are label-free, shared across workflows, and scored both ways.
    if cut is None:
        cut = len(ids)//2
    masks = np.zeros((REPS,len(ids)),dtype=bool)
    for i in range(REPS):
        def rank(j):
            s=json.dumps([ds,fold,i,ids[j]],ensure_ascii=True,separators=(',',':'))
            return sha256(s.encode('ascii')).digest()
        h=sorted(range(len(ids)),key=rank)
        masks[i,h[:cut]]=True
    return masks


def tabulate(rec):
    n=len(rec)
    st=sorted({s for s,y in rec})
    cat=sorted({y for s,y in rec},key=str.encode)
    ix={s:i for i,s in enumerate(st)}
    iy={y:i for i,y in enumerate(cat)}
    idx=np.array([ix[s]*len(cat)+iy[y] for s,y in rec],dtype=np.int64)
    def count(mask):
        return np.bincount(idx[mask],minlength=len(st)*len(cat)).reshape(len(st),len(cat))
    return count


def apply(cal,target):
    # Use calibration labels only. An all-zero state has no modal label.
    best=cal.argmax(axis=1)
    missing=cal.sum(axis=1)==0
    hit=target[np.arange(len(cal)),best]
    unseen=target[missing].sum()
    support=hit[~missing].sum()
    maximum=target.max(axis=1).sum()
    fallback=support+target[missing,cal.sum(axis=0).argmax()].sum()
    assert support<=fallback<=maximum
    return np.array([support,unseen,maximum,fallback],dtype=np.int64)


def summarize_halves(values):
    scores=values[:,0]
    lo,hi=np.quantile(scores,[0.05,0.95],method='linear')
    return dict(half_mean_matches=float(scores.mean()),half_p05_matches=float(lo),
                half_p95_matches=float(hi),half_mean_unseen=float(values[:,1].mean()),
                half_mean_ceiling=float(values[:,2].mean()))


def row(key,stats,half):
    return dict(dataset=key[0],workflow=key[1],**{k:stats[k] for k in
        ('n','pooled_ceiling','fold_ceiling','loo_matches','singleton_loss','tied_loss',
         'one_vote_loss','fallback_matches')},random_tie_expected=float(stats['random_tie_expected']),
         **summarize_halves(half))


def write(dst,name,rows):
    with (dst/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def calculate(records,dst):
    stats=defaultdict(Counter)
    pooled=defaultdict(lambda:defaultdict(Counter))
    hist=defaultdict(Counter)
    half=defaultdict(lambda:np.zeros((REPS,3),dtype=np.int64))
    cross=defaultdict(Counter)
    matched=defaultdict(lambda:np.zeros((REPS,4),dtype=np.int64))
    for (ds,fold),bucket in sorted(records.items()):
        ids=sorted(bucket)
        masks=halves(ds,fold,ids)
        if ds=='BATCH':
            assert all(cid.startswith(PREFIX) for cid in ids)
            p1=np.array([cid.startswith(PREFIX[0]) for cid in ids])
            assert any(p1) and not all(p1)
            equal_n = halves(ds,fold,ids,int(p1.sum()))
        for m in METHODS:
            k=ds,m
            rec=[bucket[cid][m] for cid in ids]
            counts=tabulate(rec)
            allcounts=counts(slice(None))
            blocks=defaultdict(Counter)
            for state,y in rec:
                blocks[state][y]+=1
                pooled[k][state][y]+=1
            stats[k].update(loo(blocks,hist[m]))
            for i,mask in enumerate(masks):
                x=counts(mask)
                z=allcounts-x
                half[k][i]+=(apply(x,z)+apply(z,x))[:3]
            if ds=='BATCH':
                for i,mask in enumerate(equal_n):
                    x=counts(mask)
                    z=allcounts-x
                    matched[m,0][i]+=apply(x,z)
                    matched[m,1][i]+=apply(z,x)
                for j,cal in enumerate((p1,~p1)):
                    training=counts(cal)
                    target=allcounts-training
                    got,unseen,cap,fb=map(int,apply(training,target))
                    seen_loss=int(target[training.sum(axis=1)>0].max(axis=1).sum())-got
                    cross[m,j].update(n=int(target.sum()),ceiling=cap,matches=got,
                                      unseen=unseen,fallback_matches=fb,seen_loss=seen_loss)
    per=[]; by=[]; hh=[]; cc=[]
    for ds in sorted({k[0] for k in stats}):
        for m in METHODS:
            k=ds,m
            t=stats[k]
            t['pooled_ceiling']=sum(max(b.values()) for b in pooled[k].values())
            assert t['fold_ceiling']>=t['pooled_ceiling']
            assert t['loo_matches']+sum(t[s] for s in ('singleton_loss','tied_loss','one_vote_loss'))==t['fold_ceiling']
            per.append(row(k,t,half[k]))
    for m in METHODS:
        keys=[k for k in stats if k[1]==m]
        totals=Counter()
        for k in keys:
            totals.update(stats[k])
        assert totals['n']==sum(map(len,records.values()))
        by.append(row(('All',m),totals,sum(half[k] for k in keys)))
        for (n,top,tied,below,preferred),freq in sorted(hist[m].items()):
            hh.append(dict(workflow=m,size=n,top=top,tied=tied,one_below=below,preferred=preferred,multiplicity=freq))
        for j in (0,1):
            vals=cross[m,j]
            assert vals['n']==sum(cid.startswith(PREFIX[1-j]) for (ds,fold),bucket in records.items() if ds=='BATCH' for cid in bucket)
            cc.append(dict(workflow=m,calibration_prefix=PREFIX[j][:5],target_prefix=PREFIX[1-j][:5],**vals))
    write(dst,'leave_one_out.csv',per)
    write(dst,'by_workflow.csv',by)
    write(dst,'histogram.csv',hh)
    write(dst,'batch_prefix.csv',cc)
    controls=[]
    for m in METHODS:
        for kind,s in zip(('pbmc1_to_pbmc2','pbmc2_to_pbmc1','reciprocal'),
                          (matched[m,0],matched[m,1],matched[m,0]+matched[m,1])):
            z={k.replace('half_',''):v for k,v in summarize_halves(s).items()}
            controls.append(dict(workflow=m,direction=kind,**z,mean_fallback=float(s[:,3].mean())))
    write(dst,'batch_matched_size.csv',controls)
    print('Match checks passed for',sum(map(len, records.values()))*len(METHODS),'outputs in',len(records),'cell strata.')
    print(len(hh),'histogram rows for',sum(x['multiplicity'] for x in hh),'blocks.')


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to retain all validity checks.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--staged',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    cfg=p.parse_args()
    cfg.out.mkdir(parents=True,exist_ok=True)
    calculate(verified(cfg.staged/'source_data'),cfg.out)


if __name__=='__main__':
    main()
