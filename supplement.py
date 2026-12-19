"""Render the archived supplemental analyses from a separate workbook.

Figure S7 reads Table S6E unless an alternative source is explicitly specified.
All calculations run locally. No original model is called.
"""
from pathlib import Path
from argparse import ArgumentParser
import itertools
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import ScalarFormatter, NullLocator
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from table_sections import read_section
from cluster_records import dataset_names, paired_records

figures = ("S3", "S4", "S5", "S6", "S7", "S8")
parser = ArgumentParser(description=__doc__)
parser.add_argument("--book", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
extra = parser.add_mutually_exclusive_group()
extra.add_argument("--clusters", type=Path, help="Optional legacy CSV override for S7 (default: Table S6E)")
extra.add_argument("--staged", type=Path, help="Directory created by stage_archive.py")
parser.add_argument("--only", nargs="+", choices=figures)
parser.add_argument("--source-only", action="store_true", help="Write only aggregate CSVs for the final layouts.")
args = parser.parse_args()
if not args.only:
    args.only = list(figures)
if args.out.resolve().is_relative_to(Path(__file__).resolve().parent):
    parser.error("Choose a private output directory outside the checkout")
if not __debug__:
    parser.error("Run without -O to preserve consistency checks")
args.out.mkdir(parents=True, exist_ok=True)
w = load_workbook(args.book, read_only=True, data_only=True)


def T(section):
    columns, rows=read_section(w,section)
    # Retain the original Figure S4 source columns after adding the decomposition.
    if section=='S3A':
        columns=columns[:18]
        rows=[r[:18] for r in rows]
    return pd.DataFrame(rows,columns=columns)
def source(id_,*frames):
    out=pd.concat([f.assign(panel=k) for k,f in frames],ignore_index=True)
    out.to_csv(args.out/f'SourceData_Fig{id_}.csv',index=False,encoding='utf-8-sig')
def fmt(d):
    return {'Baron':'Baron (human)','Baron_mouse':'Baron (mouse)','None':'None','Darmanis + PANCREAS':'Darmanis + PANCREAS'}.get(d,str(d))
order=['Baron','Baron_mouse','BATCH','Darmanis','IFNB','MARROW','PANCREAS','Silver','Zhengmix4eq']
names=['ACTINN','CellTypist','scANVI','scSorter','AUCell','scGate','AICellType','GPTCelltype']
def S3():
    orig=T('S4A')
    f=orig[orig.Method=='scANVI'].set_index('Dataset').reindex(order)
    g=orig[orig.Method=='ACTINN'].set_index('Dataset').reindex(order)
    a=(f[['Accuracy','Macro-F1','Balanced accuracy']]-g[['Accuracy','Macro-F1','Balanced accuracy']])*100
    b=T('S4B')
    assert b.Support.sum() == f.N.sum() == g.N.sum()
    b['Stratum']=pd.cut(b.Prevalence,[0,.01,.05,.1,.25,1],labels=['<1','1–<5','5–<10','10–<25','≥25'],include_lowest=True,right=False)
    assert b.Stratum.notna().all()
    for col in ['Δ accuracy term','Δ BA term']: b[col]=100*b[col]/9
    h=b.groupby('Stratum',observed=True).agg(Accuracy=('Δ accuracy term','sum'),BA=('Δ BA term','sum'),Types=('Support','size'))
    c=T('S4C').set_index('Omitted').iloc[:,1:]*100
    assert np.allclose(a.mean(),c.iloc[0]) and np.allclose(h.sum().iloc[:2],a.mean().iloc[[0,2]])
    source('S3',('A',a.reset_index()),('B',b),('C',c.reset_index()))
    print('S3',h)
    return a,h,c
def S4():
    v=T('S3B')
    a=v[v.Decision=='raw'].merge(v[v.Decision=='vote'],on=['Dataset','Category','Support'],suffixes=('_raw','_vote'),validate='one_to_one')
    a['delta_pp']=100*(a.Recall_vote-a.Recall_raw)
    a['vanish']=(a.TP_raw>0)&(a.TP_vote==0)
    a['bin']=pd.cut(a.Support,[0,10,25,50,100,200,1000],labels=['≤10','11–25','26–50','51–100','101–200','>200'])
    a['status']=np.sign(a.TP_vote-a.TP_raw).astype(int)
    b=pd.crosstab(a.bin,a.status).reindex(columns=[-1,0,1],fill_value=0)
    c=a[a.vanish].sort_values(['Dataset','Category']).copy()
    d=T('S3A').set_index('Dataset').reindex(order[1:])
    d['acc_pp']=100*(d['Voted accuracy']-d['Raw accuracy'])
    d['BA_pp']=100*(d['Voted BA']-d['Raw BA'])
    assert a.Support.sum() == d.N.sum() and not c.Calls_vote.any()
    assert np.allclose(a.groupby('Dataset').delta_pp.mean().reindex(d.index),d.BA_pp)
    source('S4',('A–C',a),('D',d.reset_index()))
    print('S4',b, d[['acc_pp','BA_pp']])
    return a,b,c,d
def S5():
    a=T('S4B').rename(columns={'Reference category':'Category'})
    s=T('S5C')
    j=a.merge(s[s.Method=='scSorter'],on=['Dataset','Category','Support'],validate='one_to_one')
    assert len(j) == len(a) and j.Support.sum() == a.Support.sum()
    frames=[]
    for method,mc,tc in [('scANVI','scANVI calls','scANVI TP'),('scSorter','Unique calls','TP')]:
        f=j[['Dataset','Category','Support',mc,tc]].copy().rename(columns={mc:'Called',tc:'TP'})
        f['Workflow']=method
        f['N']=f.groupby('Dataset').Support.transform('sum')
        f['FP']=f.Called-f.TP
        f['FN']=f.Support-f.TP
        f['net_pp']=100*(f.FP-f.FN)/f.N
        f['absolute_pp']=f.net_pp.abs()
        f['membership_pct']=100*(f.FP+f.FN)/f.N
        assert (f.membership_pct+1e-9>=f.absolute_pp).all()
        assert np.allclose(f.groupby('Dataset').net_pp.sum(),0)
        frames.append(f)
    x=pd.concat(frames,ignore_index=True)
    y=x.groupby(['Dataset','Workflow']).agg(total_variation=('absolute_pp','sum'),error_rate=('membership_pct','sum'))/2
    y['offset_pp']=y.error_rate-y.total_variation
    y=y.reset_index()
    print('S5 max',x.absolute_pp.max(),x.membership_pct.max(),y.round(3).to_string(index=False))
    print(x.assign(gap=x.membership_pct-x.absolute_pp).nlargest(7,'gap')[['Dataset','Category','Workflow','net_pp','membership_pct']])
    source('S5',('A,B',x),('C,D',y))
    return x,y
def S6():
    a=T('S5B')
    a['breadth']=100*a['Mean size']/a.K
    for c in ['Observed','Expected','Excess']: a[c]=100*a[c]
    assert np.allclose(a.Observed-a.Expected,a.Excess) and a.N.sum() == T("S4A").N.sum()
    source('S6',('A–D',a))
    print('S6',a.groupby('Method')[['Observed','Expected','Excess']].mean())
    return [a[a.Method==method].set_index('Dataset').reindex(order) for method in names[4:6]]
def paired_audit():
    if args.clusters:
        return pd.read_csv(args.clusters, keep_default_na=False)
    if not args.staged:
        return pd.DataFrame.from_records(paired_records(w))
    folder = args.staged / "figures" / "fig5" / "data"
    merged = pd.read_csv(folder / "paired_marker_audit.csv", keep_default_na=False)
    calls = pd.read_csv(folder / "cluster_bounds.csv", keep_default_na=False)
    x = merged[["dataset_id", "aic_cluster", "n_cells"]].rename(columns={"aic_cluster": "cluster"})
    for method, key in [("AICellType", "aic_cluster"), ("GPTCelltype", "gpt_cluster")]:
        index = pd.MultiIndex.from_frame(merged[["dataset_id", key]])
        subset = calls.loc[calls.method == method].set_index(["dataset_id", "cluster"], verify_integrity=True)
        assert np.array_equal(subset.loc[index, "n_cells"].values, x.n_cells.values)
        x[method] = subset.loc[index, "raw_emitted_name"].values
    for method in ["AICellType", "GPTCelltype"]:
        x[method + "_clusters_per_name"] = x.groupby(["dataset_id", method]).cluster.transform("size")
    for col in ["aic_marker_genes", "gpt_marker_genes", "ordered_markers_equal", "marker_sets_equal"]:
        x[col] = merged[col]
    x["shared_top10"] = [len(set(a.split("|")) & set(b.split("|")))
                         for a, b in zip(x.aic_marker_genes, x.gpt_marker_genes)]
    return x


def S7():
    x = paired_audit()
    audit = T("S6C").loc[lambda t: t["Fig. 5"] == "Yes"].set_index("Dataset", verify_integrity=True)
    if "Table_S2A" in w.defined_names:
        x["Dataset"] = x["dataset_id"].map(dataset_names(w))
    else:
        # Legacy workbooks predate the ID registry and have distinct cohort sizes.
        by_size = audit.reset_index().set_index("N", verify_integrity=True)["Dataset"]
        x["Dataset"] = x.groupby("dataset_id").n_cells.transform("sum").map(by_size)
    assert set(x.Dataset) == set(audit.index)
    ranks=np.zeros((10,11),dtype=int)
    assert len(x) == audit["Matched groups"].sum() and x.n_cells.sum() == audit["N"].sum() and x.Dataset.notna().all()
    for r in x.itertuples():
        left,right=r.aic_marker_genes.split('|'),r.gpt_marker_genes.split('|')
        assert len(set(left))==len(set(right))==10 and len(set(left)&set(right))==r.shared_top10
        for i,g in enumerate(left): ranks[i,right.index(g) if g in right else 10]+=1
    rows=[]
    for ds,g in x.groupby('Dataset'):
        au=audit.loc[ds]
        assert g.n_cells.sum() == au["N"] and len(g) == au["Matched groups"]
        assert g.ordered_markers_equal.sum()==au['Same ordered genes'] and g.marker_sets_equal.sum()==au['Same gene set']
        c=np.zeros(4,dtype=int)
        for i,j in itertools.combinations(g.itertuples(),2):
            c[int(i.AICellType==j.AICellType)+2*int(i.GPTCelltype==j.GPTCelltype)]+=1
        rows.append([ds,*c])
    p=pd.DataFrame(rows,columns=['Dataset','Neither','AICellType only','GPTCelltype only','Both']).set_index('Dataset').reindex(order)
    z=T('S6B').query('Clusters>1').copy()
    z['loss_pct']=100*z['Lost matches']/z['Sum of cluster maxima']
    assert (p[['AICellType only','Both']].sum().sum()==sum(v*(v-1)//2 for v in z[z.Method=='AICellType'].Clusters))
    assert np.array_equal(z.groupby('Method')['Lost matches'].sum().values,T('S6A').assign(loss=lambda a:a['Cluster max count']-a['Name max count']).groupby('Method').loss.sum().values)
    b=pd.DataFrame(ranks,index=range(1,11),columns=[str(i) for i in range(1,11)]+['Absent']).rename_axis('AICellType rank')
    source('S7',('A',x),('B',b.reset_index()),('C',p.reset_index()),('D',z))
    print('S7',p,p.sum(),z.groupby('Method').loss_pct.agg(['size','max']),ranks.max(),ranks[-1])
    return x,ranks,p,z
def pairings(items):
    if not items:
        yield []
        return
    for j in items[1:]:
        for pp in pairings([x for x in items[1:] if x!=j]):
            yield [(items[0],j)]+pp
def S8():
    p=list(pairings(names))
    v=T('S7A')
    d={frozenset(k):s.set_index('Dataset')['Pairwise ARI'] for k,s in v.groupby(['First workflow','Second workflow'])}
    z=pd.DataFrame([sum(d[frozenset(k)] for k in ps)/4 for ps in p]).reset_index(drop=True)[order[1:]]
    a=z.mean(axis=1)
    b=z.iloc[0]-z.iloc[1:].max()
    q=(z.sum(axis=1).values[:,None]-z)/7
    c=q.iloc[0]-q.iloc[1:].max()
    assert z.shape==(105,8) and z.notna().all().all()
    closest=a.nlargest(3).index
    shared = set.intersection(*(set(p[i]) for i in closest))
    different = [[k for k in p[i] if k not in shared] for i in closest]
    assert all(len(row) == 2 for row in different), "Panel D requires two varying pairs"
    e = pd.DataFrame([[d[frozenset(k)].mean() for k in row] for row in different], index=closest)
    z['All']=a
    z['Pairing']=[' | '.join(u+' + '+r for u,r in ps) for ps in p]
    z['id']=z.index
    source('S8',('A–C',z.join(q.add_prefix('Omit '))),('D',v))
    print('S8',z.loc[closest,['All','Pairing']].to_string(index=False),b,c,e)
    return a,b,c,e,different
try:
    builders = dict(zip(figures, (S3, S4, S5, S6, S7, S8)))
    all_data = {k: builders[k]() for k in args.only}
finally:
    w.close()
if args.source_only:
    raise SystemExit(0)


ink='#192D40';dim='#506579';line='#A9BDCB';grid='#DEE7ED';blue='#175880';purple='#76508E';teal='#00766C';red='#B54822';orange='#AF5A1D';light='#B3CBD9';pale='#EEF4F8'
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':7.3,'axes.labelsize':7.5,'axes.labelcolor':ink,'text.color':ink,'axes.edgecolor':line,'xtick.color':dim,'ytick.color':dim,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'pdf.fonttype':42,'axes.linewidth':.6,'axes.spines.right':False,'axes.spines.top':False,'legend.frameon':False,'xtick.major.size':2.7,'ytick.major.size':2.7,'xtick.major.width':.6,'ytick.major.width':.6,'axes.unicode_minus':True,'axes.axisbelow':True})
W=172
def page(h):
    global F,H
    H=h
    F=plt.figure(figsize=(W/25.4,H/25.4),facecolor='white')
def text(x,y,msg,size=7.2,c=ink,ha='left',bold=False):
    F.text(x/W,1-y/H,msg,fontsize=size,color=c,ha=ha,va='center',weight='bold' if bold else 'normal')
def title(x,y,k,msg):
    text(x,y,k,10.8,ink,bold=True)
    text(x+5.4,y+.1,msg,8.6,ink,bold=True)
def ax(x,y,w,h):
    return F.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def rows(a,idx,labels=True):
    a.set_yticks(range(len(idx)),[fmt(u) if labels else '' for u in idx])
    a.set_ylim(len(idx)-.5,-.5)
    a.spines['left'].set_visible(False)
    a.tick_params(axis='y',length=0)
    a.grid(axis='x',color=grid,lw=.5)
    for j in range(0,len(idx),2): a.axhspan(j-.46,j+.46,color=pale,zorder=-2,lw=0)
def dot(a,x,y,col,mark='o',s=21,open_=False):
    a.scatter(x,y,marker=mark,facecolor=('white' if open_ else col),edgecolor=(col if open_ else 'white'),linewidths=(1.0 if open_ else .45),s=s,zorder=4)
def sym(c,m,txt,empty=False):
    return Line2D([],[],color=c,mec=c,mfc='white' if empty else c,marker=m,label=txt,ms=4.5,lw=0)
def key(x,y,*symbols):
    F.legend(handles=symbols,loc='center left',bbox_to_anchor=(x/W,1-y/H),ncol=len(symbols),borderaxespad=0,handletextpad=.15,columnspacing=1.1,handlelength=1.2)
def pair(a,l,r,c1=blue,c2=red,offs=.1,open_=False):
    y=np.arange(len(l))
    for i,(j,k) in enumerate(zip(l,r)):
        a.plot([j,k],[i-offs,i+offs],color=line,lw=1.2,zorder=1)
    dot(a,l,y-offs,c1,'o',21,open_)
    dot(a,r,y+offs,c2,'s',20)
def zero(a):
    a.axvline(0,color=dim,zorder=1,lw=.7)
def save(k):
    F.canvas.draw()
    for ext in ['pdf','png']:
        F.savefig(args.out/f'Figure_{k}.{ext}',dpi=600,facecolor='white')
    plt.close(F)
def plot3(a,h,c):
    page(139)
    title(1,4,'A','scANVI minus ACTINN')
    key(89,4,sym(blue,'o','Accuracy'),sym(purple,'D','Macro-F1'),sym(red,'s','Balanced accuracy'))
    t=ax(23,10,145,49);rows(t,a.index);zero(t)
    for i in range(len(a)):
        r=a.iloc[i]
        t.hlines(i,r.min(),r.max(),color=line,lw=.8)
    for j,(m,col) in enumerate(zip('oDs',[blue,purple,red])):
        dot(t,a.iloc[:,j],np.arange(9)+(j-1)*.2,col,m,17)
    t.set(xticks=[-4,0,4,8,12,16,20],xlim=(-5,20),xlabel='Difference (percentage points)')
    title(1,76,'B','Contribution by prevalence')
    title(79,76,'C','Sensitivity to omissions')
    text(2,83,'Type prevalence (%)',7,dim)
    text(80,83,'Omitted',7,dim)
    t=ax(23,88,49,40)
    rows(t,h.index)
    y=np.arange(len(h))
    for k,col in [(0,blue),(1,red)]:
        t.barh(y+(k-.5)*.32,h.iloc[:,k],height=.29,color=col)
    zero(t);t.set(xlim=(-1.5,3.5),xticks=[-1,0,1,2,3],xlabel='Contribution (percentage points)')
    t=ax(112,88,56,40)
    rows(t,c.index);zero(t)
    for j,(m,col) in enumerate(zip('oDs',[blue,purple,red])):
        dot(t,c.iloc[:,j],np.arange(len(c))+(j-1)*.15,col,m,14)
    t.set(xlim=(-1.8,7.1),xticks=[-1,0,2,4,6],xlabel='Difference (percentage points)')
def plot4(a,b,c,d):
    page(141)
    title(1,4,'A','CellTypist recall after voting')
    title(89,4,'B','Direction of change')
    t=ax(15,14,65,45)
    t.set_xscale('log')
    t.axhline(0,color=dim,lw=.65)
    t.grid(axis='y',lw=.5,color=grid)
    for k,col,m in [(-1,red,'v'),(1,teal,'^'),(0,dim,'o')]:
        part=a[(a.status==k)&~a.vanish]
        dot(t,part.Support,part.delta_pp,col,m,18)
    g=c.groupby(['Support','delta_pp']).size()
    for (u,v),r in g.items():
        dot(t,[u],[v],ink,'D',26*r,True)
        if r>1:t.text(u*1.07,v+7,'×'+str(r),fontsize=7,color=ink)
    t.set(xlim=(1.4,1100),ylim=(-109,29),yticks=[-100,-75,-50,-25,0,25],xlabel='Reference cells per type (log scale)',ylabel='Change in recall (pp)')
    t.set_xticks([2,5,10,25,50,100,250,500],['2','5','10','25','50','100','250','500']);t.xaxis.set_minor_locator(NullLocator())
    key(13,9,sym(ink,'D','No correct calls after voting',True))
    t=ax(110,14,58,45)
    rows(t,b.index)
    t.set(xlabel='Number of types',xticks=[0,4,8,12,16],xlim=(0,16))
    text(89,10,'Cells',7,dim)
    key(112,9,sym(red,'v','Lower'),sym(dim,'o','Same'),sym(teal,'^','Higher'))
    for i,col in enumerate([red,'#98AAB9',teal]):
        t.barh(np.arange(6),b.iloc[:,i],left=b.iloc[:,:i].sum(axis=1),height=.6,color=col,edgecolor='white',lw=.5)
    title(1,77,'C','Types with no calls after voting')
    title(89,77,'D','Changing the weight of each type')
    text(2,84,'Dataset and type',7,dim);text(79,84,'Cells',7,dim,ha='right')
    t=ax(42,90,28,39)
    pretty = {"Baron_mouse": "Mouse"}
    def short_name(t):
        return t.replace("_", " ").replace("Helper2", "helper 2").replace("Dendritic", "dendritic")
    labels = [f"{pretty.get(r.Dataset, r.Dataset)} · {short_name(r.Category)}" for r in c.itertuples()]
    rows(t,labels)
    t.barh(np.arange(len(c)),c.Recall_raw*100,height=.54,color=blue)
    for i,n in enumerate(c.Support):t.text(1.21,i,str(n),transform=t.get_yaxis_transform(),ha='right',va='center',fontsize=7)
    t.set(xlim=(0,100),xticks=[0,50,100],xlabel='Initial recall (%)')
    key(104,84,sym(blue,'o','Accuracy'),sym(red,'s','Balanced accuracy'))
    t=ax(111,90,57,39);rows(t,d.index);pair(t,d.acc_pp,d.BA_pp,offs=.14)
    t.set(xlim=(-30,1.8),xticks=[-30,-20,-10,0],xlabel='Change after voting (pp)')
    zero(t)
def plot5(x,y):
    page(140)
    for j,method in enumerate(['scANVI','scSorter']):
        title(1+86*j,4,'AB'[j],method)
        t=ax(15+86*j,11,66,48)
        u=x[x.Workflow==method]
        t.fill_between([0,25],[0,25],[25,25],color='#EFF5F8',zorder=-3)
        t.plot([0,25],[0,25],color=dim,lw=.65,ls='--')
        for ds,m,col in [('Other','o',purple),('Silver','D',red),('IFNB','s',teal)]:
            r=u[~u.Dataset.isin(['IFNB','Silver'])] if ds=='Other' else u[u.Dataset==ds]
            dot(t,r.absolute_pp,r.membership_pct,col,m,17 if ds=='Other' else 23)
        t.set(xlim=(-.6,25),ylim=(-.75,25),xticks=[0,5,10,15,20,25],yticks=[0,5,10,15,20,25],xlabel='Absolute change in abundance (pp)',ylabel='Membership difference (%)')
        r=u[(u.Dataset=='Silver')&(u.Category=='CD4+/CD25 T Reg')].iloc[0]
        t.annotate('CD4+/CD25 T Reg',xy=(r.absolute_pp,r.membership_pct),xytext=(.55,21.8 if j else 21.8),fontsize=6.9,arrowprops={'arrowstyle':'-','color':dim,'lw':.6})
    key(112,4,sym(purple,'o','Other datasets'),sym(red,'D','Silver'),sym(teal,'s','IFNB'))
    title(1,77,'C','Change in cell composition')
    title(88,77,'D','Errors concealed by offsetting counts')
    key(57,84,sym(blue,'o','scANVI'),sym(red,'s','scSorter'))
    for j,col in enumerate(['total_variation','offset_pp']):
        t=ax(23+j*86,90,59,38)
        rows(t,order)
        q=y.pivot(index='Dataset',columns='Workflow',values=col).reindex(order)
        pair(t,q.scANVI,q.scSorter,offs=.13)
        t.set(xlim=(-1,27) if not j else (-1,40),xlabel='Total variation distance (%)' if not j else 'Error rate minus total variation (pp)')
def plot6(f,g):
    page(137)
    for j,(z,name) in enumerate([(f,'AUCell'),(g,'scGate')]):
        title(1+j*86,4,'AB'[j],name)
        t=ax(23+j*86,13,59,43)
        rows(t,z.index)
        pair(t,z.Expected,z.Observed,dim,teal,offs=.13,open_=True)
        t.set(xlim=(-3,104),xticks=[0,25,50,75,100],xlabel='Reference in candidate set (%)')
    key(111,4,sym(dim,'o','Expected',True),sym(teal,'s','Observed'))
    title(1,74,'C','Containment above expectation')
    title(87,74,'D','Candidate set breadth')
    key(125,74,sym(blue,'o','AUCell'),sym(red,'s','scGate'))
    for j,col in enumerate(['Excess','breadth']):
        t=ax(23+j*86,82,59,43)
        rows(t,order);pair(t,f[col],g[col],offs=.11)
        if not j: t.set(xlim=(-3,75),xticks=[0,20,40,60],xlabel='Observed minus expected (pp)')
        else: t.set(xlim=(-3,104),xticks=[0,25,50,75,100],xlabel='Mean candidate set size (% of K)')


def plot7(x,r,p,z):
    page(141)
    title(1,4,'A','Overlap of the ten input markers')
    title(86,4,'B','Marker ranks across workflows')
    t=ax(13,16,63,42)
    seq=x.groupby(['shared_top10','ordered_markers_equal']).size().unstack(fill_value=0).reindex(np.arange(11),fill_value=0)
    t.grid(axis='y',color=grid,lw=.5)
    t.bar(seq.index,seq[False],color=blue,width=.8)
    t.bar(seq.index,seq[True],bottom=seq[False],color=orange,width=.8)
    t.set(xticks=np.arange(11),yticks=[0,10,20,30,40,50],ylim=(0,57),xlabel='Shared marker genes',ylabel='Clusters')
    key(6,10,sym(blue,'s','Lists differ'),sym(orange,'s','Same ordered list'))
    t=ax(96,16,57,42)
    cm=LinearSegmentedColormap.from_list('ocean',['#EFF5F7','#80BFCA','#19587A'])
    m=t.imshow(r/len(x)*100,cmap=cm,vmin=0,vmax=65,aspect='auto')
    t.set_xticks(range(11),[str(i) for i in range(1,11)]+['–'])
    t.set_yticks(range(10),range(1,11))
    t.set(xlabel='GPTCelltype rank',ylabel='AICellType rank')
    t.axvline(9.5,color=ink,lw=.8)
    t.tick_params(length=0)
    text(96,10,'Clusters (%)',7,dim)
    cb=F.colorbar(m,cax=ax(157,16,2.5,42),ticks=[0,20,40,60])
    cb.ax.set_label('<colorbar>')
    cb.outline.set_visible(False)
    title(1,76,'C','Pairs of clusters with a shared name')
    title(86,76,'D','Effect of pooling repeated names')
    key(2,83,sym(blue,'s','AICellType only'),sym(purple,'s','Both'),sym(orange,'s','GPTCelltype only'))
    key(99,83,sym(blue,'o','AICellType'),sym(orange,'s','GPTCelltype'))
    q=p[p.iloc[:,1:].sum(axis=1)>0][['AICellType only','Both','GPTCelltype only']]
    t=ax(23,91,53,37);rows(t,q.index)
    for j,col in enumerate([blue,purple,orange]):
        t.barh(np.arange(len(q)),q.iloc[:,j],left=q.iloc[:,:j].sum(axis=1),height=.55,color=col,edgecolor='white',lw=.6)
    t.set(xlim=(0,15),xticks=[0,3,6,9,12,15],xlabel='Cluster pairs')
    t=ax(109,91,58,37);rows(t,q.index)
    for j,ds in enumerate(q.index):
        for k,(method,col,m) in enumerate([('AICellType',blue,'o'),('GPTCelltype',orange,'s')]):
            vals=z[(z.Method==method)&(z.Dataset==ds)].loss_pct
            for h,(val,count) in enumerate(vals.value_counts().items()):
                dot(t,[val],[j+(k-.5)*.37],col,m,16+10*(count-1))
                if count>1:
                    t.text(val+2.7,j+(k-.5)*.37,'×'+str(count),color=col,fontsize=6.6,va='center')
    t.set(xlim=(-3,45),xticks=[0,10,20,30,40],xlabel='Loss of attainable matches (%)')
def plot8(a,b,c,e,ps):
    page(142)
    title(1,4,'A','All 105 ways to form four pairs')
    title(87,4,'B','Advantage within each dataset')
    t=ax(14,12,62,46)
    t.grid(axis='y',color=grid,lw=.5)
    t.scatter(np.arange(1,106),a.sort_values(ascending=False),s=9,c=blue,linewidths=0)
    rank = int(a.rank(method="min", ascending=False).iloc[0])
    dot(t,[rank],[a.iloc[0]],red,'D',28)
    t.annotate(f'Mathematical groups\n{a.iloc[0]:.3f}',xy=(rank,a.iloc[0]),xytext=(30,.648),fontsize=7,ha='left',color=red,arrowprops={'arrowstyle':'-','color':red,'lw':.7})
    t.set(xlim=(-3,109),ylim=(a.min()-.02,.691),xticks=[1,25,50,75,105],ylabel='Mean pairwise ARI',xlabel='Rank by mean agreement')
    t=ax(110,12,57,46);rows(t,b.index);zero(t)
    for j,x in enumerate(b.values):
        t.plot([0,x],[j,j],color=red if x<0 else teal,lw=1.7)
        dot(t,[x],[j],red if x<0 else teal,'<' if x<0 else '>',25)
    t.set(xlim=(-.013,.037),xticks=[-.01,0,.01,.02,.03],xlabel='Mean ARI minus best alternative')
    title(1,76,'C','Omitting one dataset at a time')
    title(87,76,'D','Three highest-scoring pairings')
    t=ax(23,88,53,41)
    rows(t,c.index)
    text(2,82,'Omitted',7,dim)
    for i,x in enumerate(c):
        t.plot([0,x],[i,i],color=blue,lw=1.5)
        dot(t,[x],[i],blue,'o',17)
    t.axvline(a.iloc[0] - a.iloc[1:].max(),lw=.85,ls='--',color=red)
    text(55,82,'All datasets',7,red)
    t.set(xlim=(0,.019),xticks=[0,.005,.01,.015],xlabel='Mean ARI minus best alternative')
    text(88,83,'Pairs that change',7,dim)
    text(170,83,'Rank',7,dim,ha='right')
    t=ax(123,88,39,41)
    ys=[0,1,2.6,3.6,5.2,6.2]
    labs=[u+' + '+w for alt in ps for u,w in alt[:2]]
    t.set_yticks(ys,labs)
    t.set_ylim(6.8,-.65);t.tick_params(axis='y',length=0)
    t.grid(axis='x',color=grid,lw=.55)
    for j,v in enumerate(e.iloc[:,:2].to_numpy()):
        h=ys[2*j:2*j+2]
        t.axhspan(h[0]-.5,h[1]+.5,color=pale if j else '#FFF0E9',zorder=-2)
        t.plot(v,h,color=line,lw=1)
        t.text(1.13,np.mean(h),str(j+1),transform=t.get_yaxis_transform(),ha='center',va='center',weight='bold',color=red if not j else blue,fontsize=8.0)
        dot(t,v,h,red if not j else blue,'D' if not j else 'o',21)
    t.set(xticks=[.65,.70,.75,.80,.85,.90],xlim=(.64,.91),xlabel='Pairwise ARI')
renderers = dict(zip(figures, (plot3, plot4, plot5, plot6, plot7, plot8)))
for key_, values in all_data.items():
    renderers[key_](*values)
    save(key_)
