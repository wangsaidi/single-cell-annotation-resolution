"""Paired native marker calls and archived RNA. All inputs are loaded locally."""
from pathlib import Path
from dataclasses import dataclass
from collections import Counter
import hashlib,json
import pandas as pd
import numpy as np
BASE=Path(__file__).resolve().parent
DATA=BASE/'data'
COHORTS=("Baron","Baron_mouse","Darmanis","Silver","Zhengmix4eq","BATCH","IFNB","MARROW","PANCREAS")
DS=("Baron human","Baron mouse","Darmanis","Silver","Zhengmix4eq","BATCH","IFNB","MARROW","PANCREAS")
METHODS=("AUCell","scGate")
GRIDCOLS=("#166A76","#DFAD4B","#9F6781","#78A7A8","#9F8655","#7E7794","#628CA9","#497D65","#B66A4F")


@dataclass
class Evidence:
    cells: pd.DataFrame
    groups: list
    classes: pd.DataFrame
    folds: pd.DataFrame


_cache=(None,None)


def evidence(cells):
    global _cache
    if cells is _cache[0]:
        return _cache[1]
    frame=cells[["dataset","truth","cell_id","fold"]].copy()
    for m,key in enumerate(("aucell","scgate")):
        sets=cells[key]
        size=sets.map(len)
        inside=np.array([y in s for y,s in zip(frame.truth,sets)])
        frame[f"w{m}"]=size
        frame[f"one{m}"]=size.eq(1)
        frame[f"hit{m}"]=size.eq(1)&inside
        frame[f"inc{m}"]=inside
        frame[f"out{m}"]=np.select([size.eq(0),size.eq(1)&~inside,size.eq(1)&inside,inside],[0,1,2,3],4)
        frame[f"call{m}"]=[s[0] if len(s)==1 else "" for s in sets]
    frame["shared"]=[len(set(a)&set(b)) for a,b in zip(cells.aucell,cells.scgate)]
    frame["union"]=frame.w0+frame.w1-frame.shared
    frame["available"]=cells.aucell_truth_signature_available
    assert frame.available.eq(cells.scgate_truth_signature_available).all()
    frame["relation"]=np.select(
        [frame.shared.eq(frame.w0)&frame.shared.eq(frame.w1),frame.shared.eq(frame.w0),
         frame.shared.eq(frame.w1),frame.shared.gt(0)], [0,1,2,3],4)
    groups=[frame.loc[frame.dataset.eq(k)] for k in COHORTS]
    classes=[]
    for num,sub in enumerate(groups):
        for y,part in sub.groupby("truth"):
            row=dict(cohort=num,label=y,n=len(part),both=(part.hit0&part.hit1).mean())
            for m in range(2):
                tp=part[f"hit{m}"].sum()
                called=sub[f"call{m}"].eq(y).sum()
                row.update({f"h{m}":tp/len(part),f"i{m}":part[f"inc{m}"].mean(),
                            f"p{m}":tp/called if called else np.nan,
                            f"call{m}":called,f"tp{m}":tp})
            classes.append(row)
    cl=pd.DataFrame(classes)
    cl["prevalence"]=cl.n/cl.groupby("cohort").n.transform("sum")
    folds=frame.groupby(["dataset","fold"])[["hit0","hit1","inc0","inc1","one0","one1","w0","w1"]].mean()
    assert len(frame)==42481 and len(cl)==79 and len(folds)==45
    assert [int(frame[f"hit{m}"].sum()) for m in range(2)]==[8350,1943]
    _cache=(cells,Evidence(frame,groups,cl,folds))
    return _cache[1]


TYPES = ("acinar","ductal","alpha","beta","delta","gamma","epsilon","activated_stellate",
         "quiescent_stellate","endothelial","macrophage","mast","schwann","t_cell")
NAMES = ("Acinar","Ductal","α","β","δ","γ","ε","Act. stellate","Qui. stellate",
         "Endothelial","Macrophage","Mast","Schwann","T cell")
ABBR = ("Ac","Du","α","β","δ","γ","ε","AS","QS","En","Mφ","Ma","Sc","T")
EN = (2,3,4,5,6)
FREQ = (0,1,2,3,4,5)
ST = (7,8,9)
RARE = (6,10,11,12,13)
METHODS = ("AUCell","scGate")
REFERENCE_COLORS=("#538AA2","#BC844D","#B587AD","#3E9286","#D5A64A","#A64D73","#8A74A0",
                  "#3D7C71","#86A291","#6485A5","#978375","#A48963","#708794","#B1A68F")
ID = {k:i for i,k in enumerate(TYPES)}
BITS = 1 << np.arange(14)
class Counts:
    def __init__(self,cells):
        z=cells.loc[cells.dataset.eq("Baron")].copy()
        assert len(z)==8569 and z.cell_id.is_unique
        self.y=z.truth.map(ID).to_numpy()
        self.mask=np.column_stack([[sum(1<<ID[k] for k in s) for s in z[m]]
                                   for m in ("aucell","scgate")])
        self.member=(self.mask[:,:,None] & BITS[None,None,:])!=0
        self.size=self.member.sum(axis=2)
        self.n=np.bincount(self.y,minlength=14)
        self.hit=(self.mask & (1<<self.y[:,None]))!=0
        self.ok=self.hit & (self.size==1)
        self.state=np.where(self.ok,0,np.where(self.hit,1,np.where(self.size==1,2,3)))
        self.lib=z.cell_id.str.extract(r"^(human\d+_lib\d+)\.final_cell_",expand=False).to_numpy()
        self.libs=sorted(set(self.lib))
        assert len(self.libs)==12 and len(set(self.y))==14
        self.inc=np.stack([self.member[self.y==j].sum(axis=0) for j in range(14)])
        self.solo=np.stack([(self.mask[self.y==j,:,None]==BITS).sum(axis=0) for j in range(14)])
        self.correct=self.solo[np.arange(14),:,np.arange(14)]
        self.joint=(self.ok[:,0].astype(int)+2*self.ok[:,1]).astype(int)
        assert self.correct[1].tolist()==[395,734] and self.correct[5].tolist()==[70,0]
        assert self.inc[5,:,5].tolist()==[255,253] and self.solo[:,:,5].sum(axis=0).tolist()==[352,0]


def mask_name(mask):
    return "·".join(ABBR[i] for i in range(14) if mask&(1<<i)) or "Empty"


ENDO = ("Ngn3 low EP", "Ngn3 high EP", "Pre-endocrine", "Beta")
TYPE_NAMES = ("Low EP", "High EP", "Pre", "β")
METHODS = ("AUCell", "scGate")
METHOD_COLORS = ("#245A87", "#AE4D19")
TYPE_COLORS = ("#6889AB", "#BD8A27", "#795389", "#168475")
WIDTH_COLORS = ("#CCD8DC", "#196E91", "#85548E", "#B29E58", "#C56326")
STATUS_COLORS = ("#CBD6D9", "#8F73A7", "#12796F")
RNA_COLORS = ("#D2DADE", "#A92D66")
def _read_pancreas(cells):
    frame = cells.loc[cells.dataset.eq("PANCREAS")].set_index("cell_id", verify_integrity=True)
    assert len(frame) == 2087 and set(frame.truth) == set(ENDO)
    code = {name: 1 << j for j, name in enumerate(ENDO)}
    ref = np.array([ENDO.index(t) for t in frame.truth])
    mask = np.array([[sum(code[t] for t in s) for s in frame[m.lower()]] for m in METHODS])
    width = np.array([value.bit_count() for value in range(16)])[mask]
    eligible = (mask & (1 << ref)[None, :]) != 0
    status = np.where(eligible, np.where(width == 1, 2, 1), 0)
    assert (mask[1] == 15).all()

    counts = pd.read_csv(DATA / "pancreas_counts.csv", index_col="cell_id")
    pca = pd.read_csv(DATA / "pancreas_pca.csv", index_col="cell_id")
    assert counts.index.is_unique and pca.index.is_unique
    assert set(pca.index) == set(counts.index) and len(pca) == 627
    measured = frame.index.get_indexer(pca.index)
    assert np.all(measured >= 0)
    rna = counts.loc[pca.index, "Ins2"].to_numpy()
    assert np.isfinite(rna).all() and (rna >= 0).all()
    coordinates = pca[["PC1", "PC2"]].to_numpy()
    assert np.isfinite(coordinates).all()
    variance = pd.read_csv(DATA / "pancreas_pca_variance.csv").set_index("axis")
    return (ref, mask, width, status, measured, coordinates, (rna > 0).astype(int),
            variance.loc[["PC1", "PC2"], "explained_pct"].to_numpy())



def joint(a,b,k):
    return np.bincount(np.array(a)*k+np.array(b),minlength=k*k).reshape(k,k)
def load(sd):
    checks=json.loads((BASE/'metadata/input_hashes.json').read_text())
    for fn,sha in checks['sources'].items():assert hashlib.sha256((DATA/fn).read_bytes()).hexdigest()==sha
    z=pd.read_csv(DATA/'paired_candidate_sets.csv.gz',keep_default_na=False,dtype={'cell_id':str})
    assert len(z)==42481 and not z.duplicated(['dataset','cell_id']).any()
    markers=pd.read_csv(DATA/'matched_marker_memberships.csv')
    assert len(markers)==90 and markers.pairs_exactly_equal.all()
    h=markers.pivot(index=['dataset','fold'],columns='method',values='adapter_membership_sha256')
    assert len(h)==45 and h.AUCell.eq(h.scGate).all()
    for x in ('aucell','scgate'):z[x]=z[x].map(lambda s:tuple(sorted(s.split(';'))) if s else ())
    a=evidence(z); b=Counts(z); c=_read_pancreas(z)
    def store(name,rows,fields=None):
        pd.DataFrame(rows,columns=fields).to_csv(sd/(name+'.csv'),index=False)
    j=joint(a.cells.out0,a.cells.out1,5)
    assert j[3,3]==25665
    states=['empty','sole_wrong','sole_correct','multi_with_reference','multi_without_reference']
    store('A1_states',[(states[i],states[k],j[i,k]) for i,k in np.ndindex(j.shape)],['AUCell','scGate','cells'])
    profiles=[];flows=[]
    check=pd.read_csv(DATA/'archive_dataset_metrics.csv').set_index(['dataset','method'])
    for ds,g in zip(COHORTS,a.groups):
        K=g.truth.nunique()
        q=joint(np.minimum(g.w0,2),np.minimum(g.w1,2),3)
        for i,k in np.ndindex(q.shape): flows.append((ds,i,k,q[i,k]))
        for m,method in enumerate(METHODS):
            v=g['w'+str(m)]
            h=check.loc[(ds,method)]
            assert len(g)==h.n_cells and sum(v==1)==h.single_label_n and sum(g['hit'+str(m)])==h.correct_single_label_n
            for size,vv in enumerate(np.bincount(v,minlength=K+1)):
                profiles.append([ds,method,len(g),K,size,vv,float((v<=size).mean()),g.shared.mean()/K,(v-g.shared).mean()/K])
    store('A2_profiles',profiles,['dataset','method','n','K','set_size','cells','cumulative_fraction','shared_mean_over_K','exclusive_mean_over_K'])
    store('A2_transitions',flows,['dataset','AUCell_size_capped_at_2','scGate_size_capped_at_2','cells'])
    f=a.folds.copy()
    for m in [0,1]: f['empty'+str(m)]=a.cells.groupby(['dataset','fold'])['w'+str(m)].apply(lambda s:(s==0).mean())
    f['n']=a.cells.groupby(['dataset','fold']).size()
    f['sole_gap_pp']=100*(f.one0-f.one1);f['correct_gap_pp']=100*(f.hit0-f.hit1)
    store('A3_folds',f.reset_index())
    cl=a.classes.copy();cl['dataset']=cl.cohort.map(dict(enumerate(COHORTS)))
    cl['recovery_gap_pp']=100*(cl.h0-cl.h1)
    store('A45_types',cl)
    store('B1_membership',[(TYPES[i],METHODS[m],TYPES[k],b.n[i],b.inc[i,m,k],b.inc[i,m,k]/b.n[i]) for i,m,k in np.ndindex(b.inc.shape)],['reference','method','candidate','n','included','fraction'])
    store('B2_correct',[(t,b.n[i],*np.bincount(b.joint[b.y==i],minlength=4),*b.correct[i]) for i,t in enumerate(TYPES)],['reference','n','neither','AUCell_only','scGate_only','both','AUCell_correct','scGate_correct'])
    tables={}; rows=[]
    for k in (1,3,5):
        codes=[];lbl=[]
        for m in range(2):
            sel=b.mask[b.y==k,m]
            best=[v for v,n in sorted(Counter(sel).items(),key=lambda kv:(-kv[1],kv[0]))[:3]]
            codes.append([best.index(v) if v in best else 3 for v in sel])
            lbl.append([mask_name(v) for v in best]+['Other'])
        t=joint(*codes,4)
        tables[k]=(lbl,t)
        for i,j in np.ndindex(t.shape):rows.append([TYPES[k],lbl[0][i],lbl[1][j],t[i,j]])
    assert [int(tables[k][1].sum()) for k in (1,3,5)]==[1077,2525,255]
    store('B3_sets',rows,['reference','AUCell','scGate','n'])
    gap=(b.inc[:,0]-b.inc[:,1])/b.n[:,None]
    edges={}
    for name,refs in zip(['Endocrine','Stromal / endothelial'],[EN,ST]):
        edges[name]=sorted(((i,j) for i in refs for j in range(14) if i!=j),key=lambda ij:-abs(gap[ij]))[:10]
    store('B4_gaps',[(q,TYPES[i],TYPES[j],100*gap[i,j]) for q,vals in edges.items() for i,j in vals],['compartment','reference','candidate','AUCell_minus_scGate_pp'])
    store('B5_origins',[(TYPES[i],METHODS[m],TYPES[k],b.solo[i,m,k],b.solo[:,m,k].sum()) for i,m,k in np.ndindex(b.solo.shape)],['reference','method','sole_label','n','total'])
    assert list(b.solo[:,0,5][[2,3,4,5]])==[58,169,55,70]
    ref,mask,width,status,keep,xy,rna,var=c
    mem=z[z.dataset=='PANCREAS'].iloc[keep]
    store('C16_maps',dict(cell_id=mem.cell_id,reference=mem.truth,PC1=xy[:,0],PC2=xy[:,1],AUCell_size=width[0,keep],scGate_size=width[1,keep],Ins2_detected=rna,AUCell_status=status[0,keep],scGate_status=status[1,keep]))
    store('C78_widths',[(ENDO[i],k,4,(width[0,ref==i]==k).sum()) for i in (2,3) for k in range(5)],['reference','AUCell_size','scGate_size','cells'])
    store('C9_retention',[(ENDO[i],METHODS[m],sum(ref==i),sum(v==12),sum((v&12)==12)) for i in range(4) for m in range(2) for v in [mask[m,ref==i]]],['reference','method','n','exact_pair','both_present'])
    return a,b,c,tables,gap,edges
