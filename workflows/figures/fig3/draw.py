"""Rebuild Figure 3 from paired calls and fixed RNA coordinates, without refitting."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import sys
import pandas as pd
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch,Rectangle
from matplotlib.path import Path as Curve
from matplotlib.colors import to_rgb
from legacy import evidence
from legacy.src import panel_a as A,panel_b as B

root=Path(__file__).resolve().parent
sd=root/'source_data'
qa=root/'qa'
qa.mkdir(exist_ok=True)
matrix=pd.read_csv(root/'metadata/claim_to_evidence_matrix.tsv',sep='\t')
assert matrix.shape==(18,85)
cells=evidence.load_data()['cells']
assert cells[['truth','scanvi','scsorter']].ne('').all().all()
evidence.verify_and_export(cells,sd)
t,_=A._summary(cells)
s=B.summary(cells)
pc=pd.read_csv(sd/'C_pancreas_common_coordinates_and_RNA.csv')
assert pc[['PC1','PC2','truth','scanvi','scsorter','Ins2']].notna().all().all()
rna=pd.read_csv(sd/'C_pancreas_detection.csv').set_index(['group','gene'])
states=['Ngn3 low EP','Ngn3 high EP','Pre-endocrine','Beta']
extra=cells[(cells.dataset=='PANCREAS')&(cells.scanvi!='Beta')&(cells.scsorter=='Beta')]
census=t.loc['PANCREAS'].loc[states,['n','ca','cs']].set_axis(['Reference','scANVI','scSorter'],axis=1)
census['extra_scSorter_beta_by_reference']=extra.truth.value_counts().reindex(states,fill_value=0)
census.to_csv(sd/'C_census.csv')
assert (census.iloc[:,:3].sum(axis=0)==2087).all()
ink,sub,line='#192C3B','#40576A','#CFDBE2'
plum,teal='#76245F','#006E71'
mc=[sub,plum,teal]
methods=['Ref.','scANVI','scSorter']
W,H=172*72/25.4,190*72/25.4
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
 'svg.fonttype':'none','pdf.fonttype':42,'font.size':6.1,'svg.hashsalt':'fig3','savefig.facecolor':'white'})
fig=plt.figure(figsize=(W/72,H/72),dpi=300)
def text(ax,x,y,label,size=6,c=ink,ha='left',bold=False,style='normal'):
    return ax.text(x,y,label,fontsize=size,color=c,va='center',ha=ha,
        fontweight='bold' if bold else 'normal',fontstyle=style,clip_on=False)
def rule(ax,x,y,u,v,c=line,lw=.4):
    ax.plot([x,u],[y,v],lw=lw,color=c,solid_capstyle='butt',clip_on=False,zorder=0)
def rect(ax,x,y,w,h,c):
    ax.add_patch(Rectangle((x,y),w,h,fc=c,ec='none',clip_on=False))
def key(ax,x,y,label,m,c):
    ax.plot(x,y,ls='none',marker=m,ms=3.6,color=c,mew=0,clip_on=False)
    text(ax,x+4,y,label,5.8)
def dot(ax,x,y,d,area=10):
    c=plum if d>0 else teal if d<0 else sub
    ax.scatter([x],[y],s=area,marker='o' if d>0 else 's' if d<0 else 'D',
      facecolor=c if d>0 else 'white',edgecolors=c,lw=.55,clip_on=False,zorder=2)
panels={}
def panel(pid,x,y,w,h,title):
    ax=fig.add_axes([x/W,1-(y+h)/H,w/W,h/H],label=pid)
    ax.set(xlim=(0,w),ylim=(h,0))
    ax.set_axis_off()
    text(ax,0,0,pid,7.4,plum,bold=True)
    text(ax,11.5,0,title,6.65,ink,bold=True,style='italic' if pid=='c5' else 'normal')
    panels[pid]=ax
    return ax
def section(y,letter,title,n):
    fig.text(3/W,1-y/H,letter,fontsize=9.7,va='center',color=plum,weight='bold')
    fig.text(15/W,1-y/H,title,fontsize=8.5,va='center',color=ink,weight='bold')
    fig.text(1-4/W,1-y/H,n,fontsize=6.3,va='center',ha='right',color=sub)
    fig.add_artist(mpl.lines.Line2D([3/W,1-3/W],[1-(y+6)/H]*2,transform=fig.transFigure,lw=.6,color=line))
def headers(ax,xs,y):
    for x,k,c in zip(xs,methods,mc): text(ax,x,y,k,5.7,c,'center',True)
def values(ax,xs,y,nums):
    for x,n,c in zip(xs,nums,mc):
        rect(ax,x-10,y-3.65,20,7.3,B.tint(c,.085))
        text(ax,x,y,f'{int(n):,}',5.95,c,'center',True)
section(6,'A','Cell-type recovery and population size','9 datasets   ·   42,481 cells')
a=panel('a1',3,20,260,81,'Recall by dataset')
text(a,78,0,'scANVI − scSorter (percentage points)',5.9,sub)
text(a,228,0,'Types by higher recall',5.9,sub,'center',True)
dot(a,190,8,1,7)
dot(a,218,8,-1,7)
dot(a,250,8,0,6)
xx=lambda v:50+(v+32)*1.42
for v in [-30,0,30,60]:
    rule(a,xx(v),13,xx(v),77,sub if not v else line,.55 if not v else .35)
    text(a,xx(v),8,f'{v:+d}' if v else '0',5.7,sub,'center')
assert t.gap.min()>-32 and t.gap.max()<68
for x,k,d,c in zip([204,234,259],['scANVI','scSorter','Tie'],[1,-1,0],[plum,teal,sub]):
    text(a,x,8,k,5.7,c,'center',True)
    text(a,x,80,str(np.sign(t.delta).eq(d).sum()),6.15,c,'center',True)
text(a,191,80,'All',5.7,sub,'right')

for j,ds in enumerate(A.DS):
    y=15+j*7.15
    z=t.loc[ds]
    text(a,0,y,{'Baron':'Human Baron','Baron_mouse':'Mouse Baron'}.get(ds,ds),5.95)
    rule(a,48,y,194,y)
    for x,d,c in zip([204,234,259],[1,-1,0],[plum,teal,sub]):
        text(a,x,y,str(np.sign(z.delta).eq(d).sum()),5.95,c,'center')
    lanes=[0,-1,1,-2,2,-3,3,-4,4,-5,5]
    last=dict.fromkeys(lanes,-10**6)
    for gap in sorted(z.gap):
        u=next(l for l in lanes if xx(gap)-last[l]>2.55)
        last[u]=xx(gap)
        dot(a,xx(gap),y+u*.77,gap,4.1)
a=panel('a2',275,20,209,81,'Shared recovery')
text(a,78,0,'Reference cells',5.8,sub)
def area(n):return 3+.014*n
for x,n in [(131,100),(166,2000)]:
    dot(a,x,0,1,area(n))
    text(a,x+5,0,f'{n:,}',5.7,sub)
xx=lambda u:28+u*174
yy=lambda v:9+(68-v)*.55
for v in [-25,0,25,50]:
    rule(a,28,yy(v),31 if v else 202,yy(v),sub)
    text(a,24,yy(v),f'{v:+d}' if v else '0',5.7,sub,'right')
for u in [0,.25,.50,.75,1]:
    rule(a,xx(u),62,xx(u),64,sub)
    text(a,xx(u),69,f'{u:.0%}',5.7,sub,'center')
a.text(3,36,'Recall gap (pp)',ha='center',va='center',fontsize=5.9,color=sub,rotation=90,rotation_mode='anchor')
text(a,115,79,'Reference cells recovered by both methods',6.1,ink,'center')
for r in t.sort_values('n',ascending=False).itertuples():
    dot(a,xx(r.both/r.n),yy(r.gap),r.gap,area(r.n))
for pair,lab,dx,dy in [(('IFNB','CD14 Mono'),'CD14 Mono',6,-.8),(('PANCREAS','Pre-endocrine'),'Pre-endocrine',-42,-.7),(('Silver',A.MEMORY),'Memory T',5,-2.5)]:
    r=t.loc[pair]
    text(a,xx(r.both/r.n)+dx,yy(r.gap)+dy,lab,5.8)
a=panel('a3',3,110,187,69,'Baron cell counts')
for ds,lab,xs in [('Baron','Human',[50,72,96]),('Baron_mouse','Mouse',[124,146,170])]:
    text(a,xs[1],8,lab,6.1,ink,'center',True)
    headers(a,xs,15)
    for j,(l,short) in enumerate([('alpha','α'),('beta','β'),('delta','δ'),('activated_stellate','Act. stellate'),('quiescent_stellate','Qui. stellate'),('ductal','Ductal')]):
        y=23+8.4*j
        if ds=='Baron': text(a,0,y,short,5.95)
        r=t.loc[ds,l]
        values(a,xs,y,[r.n,r.ca,r.cs])
a=panel('a4',195,110,122,69,'Silver cell counts')
lo=A._choose(t,'low')
assert set(lo.ds)=={'Silver'}
xs=[60,82,106]
headers(a,xs,8)
for j,l in enumerate(list(lo.label)+['CD19+ B','CD56+ NK']):
    y=16+8*j+(1 if j>4 else 0)
    name={'CD4+ T Helper2':'CD4+ Th2',A.MEMORY:'CD45RO+ T','CD4+/CD25 T Reg':'CD25+ Treg',A.NAIVE:'CD45RA+ T'}.get(l,l)
    text(a,0,y,name,5.95)
    r=t.loc['Silver',l]
    values(a,xs,y,[r.n,r.ca,r.cs])
rule(a,0,52.5,116,52.5)
a=panel('a5',322,110,162,69,'High scSorter recall and excess calls')
for x,k,c in [(87,'Calls / ref.',sub),(121,'scANVI',plum),(148,'scSorter',teal)]:text(a,x,8,k,5.7,c,'center',True)
xx=lambda v:70+13*(v-.9)
for v in [1,2,3]:
    rule(a,xx(v),14,xx(v),64,sub if v==1 else line)
    text(a,xx(v),68,f'{v}×',5.7,sub,'center')
names={'CD16 Mono':'CD16 Mono','Natural killer cell':'NK','Beta':'β','Ngn3 low EP':'Ngn3 low EP','CD4 Naive T':'Naive CD4 T'}
for j,r in enumerate(A._choose(t,'high').itertuples()):
    y=17+10.5*j
    text(a,0,y,f'{r.ds}  {names[r.label]}',5.8)
    x1,x2=xx(r.ca/r.n),xx(r.cs/r.n)
    rule(a,x1,y,x2,y,'#8D9FAC',.8)
    dot(a,x1,y,1,10)
    dot(a,x2,y,-1,10)
    for x,v,c in [(121,r.ca,plum),(148,r.cs,teal)]:text(a,x,y,f'{v:,}',6,c,'center',True)
section(189,'B','Paired calls and subtype composition','IFNB   ·   13,999 cells')
def flow(ax,truth,labels,short):
    g=B.groups(labels)
    q=s.counts[B.I[truth]]
    tab=np.array([[q[np.ix_(i,j)].sum() for j in g] for i in g])
    n=int(tab.sum())
    for x,txt,c,ha in [(0,'scANVI',plum,'left'),(77,f'n = {n:,}',sub,'center'),(153,'scSorter',teal,'right')]:
        text(ax,x,9,txt,6,c,ha,True)
    scale=32/n
    def top(v):return 14+np.r_[0,np.cumsum(v[:-1]*scale+.85)]
    left,right=top(tab.sum(1)),top(tab.sum(0))
    ends=right.copy()
    target=np.unravel_index(np.where(np.eye(4,dtype=bool),-1,tab).argmax(),tab.shape)
    names=(*labels,'other')
    for i,name in enumerate(names):
        y=left[i]
        for j,v in enumerate(tab[i]):
            if v==0:continue
            z=ends[j]
            h=v*scale
            xy=[(5,y),(65,y),(88,z),(148,z),(148,z+h),(88,z+h),(65,y+h),(5,y+h),(5,y)]
            patch=Curve(xy,[1,4,4,4,2,4,4,4,79])
            ax.add_patch(PathPatch(patch,facecolor=B.tint(B.CC[name],.94 if (i,j)==target else .44),ec='none'))
            y+=h
            ends[j]+=h
        rect(ax,0,left[i],5,tab[i].sum()*scale,B.CC[name])
        rect(ax,148,right[i],5,tab[:,i].sum()*scale,B.CC[name])
    i,j=target
    text(ax,76.5,54,f'{short[i]} → {short[j]}     {tab[i,j]:,} / {n:,}',6.15,ink,'center',True)
    for j,(k,l) in enumerate(zip(names,short)):
        x=1+78*(j%2)
        y=62+7*(j//2)
        rect(ax,x,y-1.6,5,3.2,B.CC[k])
        text(ax,x+7,y,l,5.85)
    return tab
for j,(l,ref) in enumerate([('CD14 monocytes',B.CD14),('Memory CD4 T cells',B.MEMORY),('Activated T cells',B.ACT)]):
    ax=panel('b'+str(j+1),3+164*j,203,153,71,l)
    labels=B.TSTATES if j else B.MYELOID
    short=['Naive CD4 T','Memory CD4 T','Activated T','Other'] if j else ['CD14 Mono','CD16 Mono','DC','Other']
    tab=flow(ax,ref,labels,short)
    pd.DataFrame(tab,index=short,columns=short).to_csv(sd/f'B{j+1}_paired_counts.csv')
a=panel('b4',3,284,249,58,'Subtype shares within label pairs')
ans=np.vstack([s.ref,s.matrices.sum(axis=1)])
shares=[]
for j,(neg,pos,cap,den) in enumerate([(B.CD14,B.CD16,'CD16 Mono','CD14 + CD16'),(B.MEMORY,B.NAIVE,'Naive CD4 T','Naive + memory'),(B.B,B.BA,'Activated B','B + activated B')]):
    x=36+72*j
    text(a,x,9,cap,6.1,ink,bold=True)
    text(a,x,16,den,5.8,sub)
    for i,row in enumerate(ans):
        y=25+12.5*i
        if j==0:text(a,0,y,['Reference','scANVI','scSorter'][i],6,mc[i],bold=True)
        deno=row[B.I[neg]]+row[B.I[pos]]
        v=row[B.I[pos]]/deno
        shares.append([methods[i],pos,neg,row[B.I[pos]],deno,v])
        text(a,x,y,f'{v:.1%}',6.1,bold=True)
        text(a,x+61,y,f'n = {deno:,}',5.75,sub,'right')
        rect(a,x,y+4,61,2.5,'#E0E7EB')
        rect(a,x,y+4,61*v,2.5,B.CC[pos])
pd.DataFrame(shares,columns=['annotation','target','complement','target_n','total','fraction']).to_csv(sd/'B4_shares.csv',index=False)
a=panel('b5',265,284,219,58,'Reference composition of CD16 calls')
text(a,0,9,'Reference type',5.8,sub)
m=s.matrices[:,:,B.I[B.CD16]]
lab=(B.CD14,B.CD16,B.DC)
for j,k in enumerate((*lab,'other')):
    y=19+10.8*j
    rect(a,0,y-1.5,5,3,B.CC[k])
    text(a,7,y,B.SHORT[k],6)
cd16=[]
for i,row in enumerate(m):
    x=56+85*i
    text(a,x,9,methods[i+1],6,mc[i+1],bold=True)
    text(a,x+73,9,f'n = {row.sum():,}',5.8,sub,'right')
    for j,(k,g) in enumerate(zip((*lab,'other'),B.groups(lab))):
        y=19+10.8*j
        v=row[g].sum()
        cd16.append([methods[i+1],k,v,row.sum(),v/row.sum()])
        text(a,x,y,f'{v:,}',6,ink,bold=True)
        text(a,x+73,y,f'{v/row.sum():.1%}',6,ink,'right',True)
        rect(a,x,y+3.5,73,2,'#E0E7EB')
        rect(a,x,y+3.5,73*v/row.sum(),2,B.CC[k])

pd.DataFrame(cd16,columns=['method','reference','cells','calls','fraction']).to_csv(sd/'B5_origins.csv',index=False)
assert cd16[4][2]-cd16[0][2]==2248
assert cd16[5][2]-cd16[1][2]==12
assert cd16[4][3]-cd16[0][3]==2360
section(354,'C','Endocrine states and RNA detection','PANCREAS   ·   627 cells with RNA')
palette=['#50657E','#AB7817','#206AA3','#BC562D']
marks=['o','s','^','D']
muted='#D8E0E3'
xcoord=pc.PC1.to_numpy()
ycoord=pc.PC2.to_numpy()
assert -19<xcoord.min() and xcoord.max()<21 and -20<ycoord.min() and ycoord.max()<16
xx=lambda u:13+(u+19)*1.59
yy=lambda v:7+(16-v)*1.59
for j,(title,k) in enumerate(zip(['Reference','scANVI','scSorter','Paired β calls','Ins2'],['truth','scanvi','scsorter','beta','ins'])):
    a=panel('c'+str(j+1),3+j*97.5,368,91,85,title)
    rule(a,12,7,12,65)
    rule(a,12,65,79,65)
    for v in [-10,0,10]:
        rule(a,10.6,yy(v),12,yy(v),sub,.45)
        rule(a,xx(v),65,xx(v),66.6,sub,.45)
        text(a,xx(v),70,str(v).replace('-','−'),5.75,sub,'center')
        if j==0:text(a,8.5,yy(v),str(v).replace('-','−'),5.75,sub,'right')
    if j==0:
        text(a,-1,8,'PC2',5.7,sub)
    text(a,70,70,'PC1',5.7,sub)
    if j<=2:
        mapping=[(pc[k].eq(v),m,c) for v,m,c in zip(states,marks,palette)]
    elif j==3:
        both=pc.scanvi.eq('Beta') & pc.scsorter.eq('Beta')
        more=pc.scanvi.ne('Beta') & pc.scsorter.eq('Beta')
        assert both.sum()==165 and more.sum()==90
        mapping=[(~(both|more),'o',muted),(both,'s','#425D7B'),(more,'^',teal)]
    else:mapping=[(pc.Ins2.eq(0),'o',muted),(pc.Ins2.gt(0),'s','#9F305B')]
    assert np.stack([v[0] for v in mapping]).sum(0).min()==1 and sum(v[0].sum() for v in mapping)==627
    for mask,m,c in mapping:
        a.scatter(xx(xcoord[mask]),yy(ycoord[mask]),s=3.4,marker=m,c=c,edgecolor='white',lw=.12,alpha=.87)
    if j<=2:
        for off,(l,c,m) in enumerate(zip(['Ngn3 low EP','Ngn3 high EP','Pre-endocrine','β'],palette,marks)):
            if j==[0,0,1,1][off]:key(a,[7,55,13,68][off],80,l,m,c)
        if j==2:text(a,44,80,'PC1 15.53%   ·   PC2 8.05%',5.8,sub,'center')
    elif j==3:
        for x,l,m,c in zip([0,30,65],['Other','Shared','Extra'],['o','s','^'],[muted,'#425D7B',teal]):key(a,x,80,l,m,c)
    else:
        key(a,10,80,'Zero','o',muted)
        key(a,46,80,'Positive','s','#9F305B')
a=panel('c6',3,460,150,74,'Endocrine states')
text(a,0,9,'All 2,087 cells',5.9,sub)
xs=[64,93,124]
headers(a,xs,18)
for i,k in enumerate(states):
    y=27+9*i
    key(a,2,y,['Ngn3 low EP','Ngn3 high EP','Pre-endocrine','β'][i],marks[i],palette[i])
    values(a,xs,y,list(census.loc[k].values[:3]))
text(a,0,64,f'{len(extra)} additional scSorter β calls',6.1,teal,bold=True)
text(a,0,72,f"{extra.truth.eq('Pre-endocrine').sum()} pre-endocrine, {extra.truth.eq('Beta').sum()} β, {extra.truth.eq('Ngn3 high EP').sum()} Ngn3 high EP",5.8)
def shade(a,x,y,g,gene,w):
    r=rna.loc[g,gene]
    v=r.detected_fraction
    assert 0<=v<=1
    rect(a,x-w/2,y-4.95,w,9.9,B.tint('#052E4A',v))
    text(a,x,y,f'{v:.1%}',5.9,'white' if v>.56 else ink,'center',True)
a=panel('c7',165,460,150,74,'RNA by assigned type')
for x,cap in [(58,'Pre-endocrine'),(119,'β')]:
    text(a,x,9,cap,6.1,ink,'center',True)
    rule(a,x-28,14,x+28,14)
for j,g in enumerate(['scANVI Pre','scSorter Pre','scANVI Beta','scSorter Beta']):
    x=[43,72,104,133][j]
    text(a,x,19,methods[1+j%2],5.75,mc[1+j%2],'center',True)
    text(a,x,27,f"n = {int(rna.loc[g,'Ins2'].RNA_matched)}",5.75,sub,'center')
    for i,gene in enumerate(['Neurog3','Ins2','Iapp']):
        y=37+11*i
        if j==0:text(a,0,y,gene,5.95,ink,style='italic')
        shade(a,x,y,g,gene,27)
for j,v in enumerate(np.linspace(0,1,80)):
    rect(a,55+j*.84,69,1.2,3.7,B.tint('#052E4A',v))
text(a,0,71,'RNA detected',5.8)
text(a,52,71,'0%',5.8,sub,'right')
text(a,126,71,'100%',5.8,sub)
a=panel('c8',327,460,150,74,'RNA by paired labels')
for x,lab in zip([0,29,58],['Ref.','scANVI','scSorter']):
    text(a,x+6,22,lab,5.75,mc[[0,29,58].index(x)],'center',True)
for j,g in enumerate(['ref Pre / both Pre','ref Pre / scANVI Pre / scSorter Beta','ref Beta / both Beta']):
    y=37+j*11
    for x,v in zip([6,35,64],[['Pre','Pre','Pre'],['Pre','Pre','β'],['β','β','β']][j]):
        text(a,x,y,v,5.95,ink,'center')
    for i,gene in enumerate(['Ins1','Ins2','Iapp']):
        x=89+26*i
        if j==0:text(a,x,22,gene,6.1,ink,'center',True,'italic')
        shade(a,x,y,g,gene,25)
text(a,0,9,'Pre = pre-endocrine',5.8,sub)
text(a,0,71,f"Rows contain {int(rna.loc['ref Pre / both Pre','Ins2'].RNA_matched)}, {int(rna.loc['ref Pre / scANVI Pre / scSorter Beta','Ins2'].RNA_matched)} and {int(rna.loc['ref Beta / both Beta','Ins2'].RNA_matched)} cells, respectively.",5.85,sub)
with ZipFile(sd/'SourceData_Fig3.zip','w',ZIP_DEFLATED) as z:
    for f in sorted(sd.glob('*.csv')):z.write(f,f.name)
    for f in sorted((root/'legacy'/'data').glob('*')):z.write(f,'input/'+f.name)
rows=[['a1','a2'],['a3','a4','a5'],['b1','b2','b3'],['b4','b5'],['c1','c2','c3','c4','c5'],['c6','c7','c8']]
fig.canvas.draw()
for group in rows:
    anchors=[panels[k].texts[0] for k in group]
    assert all(x.get_text()==k for x,k in zip(anchors,group))
    offsets=[x.get_transform().transform(x.get_position())[1] for x in anchors]
    assert np.ptp(offsets)<.05
fig.savefig(root/'Figure_3.pdf',metadata={'CreationDate':None})
fig.savefig(root/'Figure_3.svg',metadata={'Date':None})
fig.savefig(root/'Figure_3.png',dpi=600)
plt.close(fig)
