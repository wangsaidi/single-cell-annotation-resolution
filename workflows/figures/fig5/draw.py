"""Figure 5. Rebuild the empirical comparisons and conditional reference ceilings."""
import os
from zipfile import ZipFile,ZIP_DEFLATED
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import to_rgb, LinearSegmentedColormap
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Rectangle, Wedge
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np
import data, analysis as A, source_data

root=data.ROOT
qa=root/'qa'
sd=root/'source_data'
qa.mkdir(exist_ok=True)
sd.mkdir(exist_ok=True)
matrix=pd.read_csv(root/'metadata/claim_to_evidence_matrix.tsv',sep='\t',dtype=str)
assert matrix.shape==(13,85) and (matrix.counts_toward_evidence_panel_target=='yes').sum()==12
tables=data.load_data()
case=data.verify(tables)
source_data.export(tables,case)
for fn in (A.export_a,A.export_b,A.export_c):fn(tables,sd)
frame,acinar=A.prepare(tables)
counts,names,genes=A._counts_names_and_ranks(tables)
links=A.pair_links(frame)
loss=A._cluster_losses(tables)
assert loss.pool_modal_ties.eq(1).all()
flow=frame.groupby(['aic_size','gpt_size']).n_cells.agg(['size','sum']).rename(columns={'size':'clusters','sum':'cells'})
flow.to_csv(sd/'Figure_5A2_name_multiplicity.csv')
assert links.shape[0]==289
assert frame.marker_sets_equal.sum()==54
assert len(set(genes[0])&set(genes[1]))==10 and sum(x!=y for x,y in zip(*genes))==6
assert all((root/p).is_file() for p in matrix.plot_data_path)
with ZipFile(sd/'SourceData_Fig5.zip','w',ZIP_DEFLATED) as z:
    for p in sorted(sd.glob('*.csv')):z.write(p,p.name)
    for p in sorted((root/'data').glob('*')):z.write(p,'data/'+p.name)
os.environ['SOURCE_DATE_EPOCH']='1704067200'
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
                      'font.size':6.2,'svg.fonttype':'none','svg.hashsalt':'cell-type-resolution',
                      'pdf.fonttype':42,'axes.linewidth':.6,'legend.frameon':False,'savefig.facecolor':'white'})
fig=plt.figure(figsize=(172/25.4,190/25.4),dpi=300,facecolor='white')
W,H=fig.get_size_inches()*72
panels={}
ai,gp=data.METHODS
blue,orange,inkt,muted,rule='#245A87','#A84916','#173544','#425D66','#B6CCD1'
teal,green,purple,grey,gold='#006961','#06766D','#804287','#9DAFB7','#B98529'
refcol=(green,purple,grey)
inkref=(green,purple,muted)
mc=(blue,orange)
def tint(c,p):return 1-(1-np.asarray(to_rgb(c)))*p
def tx(a,x,y,s,sz=6,c=inkt,h='left',b=False,italic=False,**kw):
    return a.text(x,y,str(s),fontsize=sz,ha=h,va='center',color=c,weight='bold' if b else 'normal',
                  style='italic' if italic else 'normal',clip_on=False,**kw)
def rec(a,x,y,w,h,c):
    a.add_patch(Rectangle((x,y),w,h,ec='none',fc=c))
def ln(a,x1,y1,x2,y2,c=rule,lw=.43):
    a.plot([x1,x2],[y1,y2],lw=lw,color=c,solid_capstyle='butt',clip_on=False)
def dot(a,x,y,c,m='o',ms=2.3):
    a.plot(x,y,marker=m,ms=ms,ls='none',color=c,mew=0,clip_on=False)
def ribbon(a,x0,x1,y0,y1,h,c):
    t=(x0+x1)/2
    a.add_patch(PathPatch(MPath([(x0,y0),(t,y0),(t,y1),(x1,y1),(x1,y1+h),
                 (t,y1+h),(t,y0+h),(x0,y0+h),(x0,y0)],[1,4,4,4,2,4,4,4,79]),fc=c,ec='none'))
def head(y,tag,title,sub):
    for x,s,sz,c,h,b in [(3,tag,10,teal,'left',True),(15,title,8.7,inkt,'left',True),
                       (W-3,sub,6.3,muted,'right',False)]:
        fig.text(x/W,1-y/H,s,ha=h,va='center',weight='bold' if b else 'normal',color=c,fontsize=sz)
    fig.add_artist(Line2D([3/W,1-3/W],[1-(y+6.3)/H]*2,color=rule,lw=.58,transform=fig.transFigure))
def panel(k,x,y,w,h):
    a=fig.add_axes([x/W,(H-y-h)/H,w/W,h/H],label=k)
    a.set(xlim=(0,w),ylim=(h,0))
    a.set_axis_off()
    panels[k]=a
    tx(a,0,3.65,k,7.1,teal,b=True)
    tx(a,11,3.65,matrix.loc[matrix.panel_id==k,'panel_title_internal'].iloc[0],6.95,inkt,b=True)
    return a
def nodes(totals,top,height,gap):
    s=height/sum(totals)
    return top+np.r_[0,np.cumsum(np.array(totals[:-1])*s+gap)],s

head(5.8,'A','Observed names and marker inputs','9 datasets     ·     88 clusters     ·     42,481 cells')
a=panel('a1',3,16,155,96)
cx,cy,r=76.5,43,25.8
angle=-90
for key,ds in A.DATASETS.items():
    sub=frame.loc[frame.dataset_id==key]
    start=angle
    for row in sub.itertuples():
        end=angle+(360-9*2.4)/88
        for radius,band,color in [(1,.175,tint(blue,.17+.83*(row.aic_size-1)/3)),
                                  (.79,.175,tint(orange,.17+.83*(row.gpt_size-1)/3)),
                                  (.58,.113,green if row.ordered_markers_equal else gold if row.marker_sets_equal else grey)]:
            a.add_patch(Wedge((cx,cy),r*radius,angle+.21,end-.21,width=r*band,fc=color,ec='none'))
        angle=end
    a.add_patch(Wedge((cx,cy),r+1,start+.15,angle-.15,width=.48,color=inkt,lw=0))
    theta=np.deg2rad((angle+start)/2)
    x=cx+35.5*np.cos(theta)+{'Baron human':10,'BATCH':-12}.get(ds,0)
    y=cy+32*np.sin(theta)
    if ds in ['Baron human','Baron mouse']:ds=ds.replace(' ','\n')
    tx(a,x,y,ds,5.75,inkt,'left' if np.cos(theta)>.3 else 'right' if np.cos(theta)<-.3 else 'center',linespacing=1.0)
    angle+=2.4
tx(a,cx,cy,len(frame),10,inkt,'center',True)
tx(a,0,83,'Pool size',5.9,muted)
for j in range(4):
    x=29+30*j
    for off,c in enumerate(mc):rec(a,x,80.2+off*3,6.3,2.65,tint(c,.17+.83*j/3))
    tx(a,x+8,83,j+1,5.85)
tx(a,0,92,'Markers',5.9,muted)
for x,c,lbl in zip([29,72,111],[green,gold,grey],['Ordered','Set only','Different']):
    rec(a,x,89.7,4.6,4.6,c)
    tx(a,x+6.5,92,lbl,5.8)

a=panel('a2',165,16,125,96)
for j,(title,measure) in enumerate([('Clusters','clusters'),('Cells','cells')]):
    mat=flow[measure].unstack(fill_value=0).to_numpy()
    x0,x1=8,117
    y=18+35*j
    tx(a,0,y-5.2,title,6.1,inkt,b=True)
    tx(a,114,y-5.2,f'n = {mat.sum():,}',5.8,muted,'right')
    sy,scale=nodes(mat.sum(axis=1),y,16.5,3.0)
    ty,_=nodes(mat.sum(axis=0),y,16.5,3.0)
    ys,yt=sy.copy(),ty.copy()
    for (i,k),v in np.ndenumerate(mat):
        if v:
            ribbon(a,x0,x1,ys[i],yt[k],v*scale,tint([green,gold,purple][i],.7))
            ys[i]+=v*scale
            yt[k]+=v*scale
    for x,pos,tot,c,align,sign in [(x0,sy,mat.sum(axis=1),blue,'right',-1),(x1,ty,mat.sum(axis=0),orange,'left',1)]:
        loc=pos+tot*scale/2
        for k in reversed(range(len(loc)-1)):loc[k]=min(loc[k],loc[k+1]-6.15)
        for k,(y0,h) in enumerate(zip(pos,tot*scale)):
            rec(a,x-1,y0,2,h,c)
            tx(a,x+sign*2.9,loc[k],k+1,5.6,c,align)
for pos,align,c,label,col in [(0,'left',blue,ai,'aic_size'),(125,'right',orange,gp,'gpt_size')]:
    tx(a,pos,83,label,6,c,align,True)
    pct=frame.loc[frame[col]>1,'n_cells'].sum()/frame.n_cells.sum()
    tx(a,pos,92,f'{pct:.1%}',6.2,c,align,True)
tx(a,62.5,92,'cells in pools >1',5.75,muted,'center')

a=panel('a3',297,16,187,96)
for x,txt,col in ((18,ai,blue),(89,'Reference',muted),(164,gp,orange)):tx(a,x,14,txt,6.1,col,'center',True)
tx(a,18,23,'Acinar cells',6,blue,'center')
tx(a,164,23,acinar.columns[0],6,orange,'center')
tx(a,164,73,acinar.columns[1],6,orange,'center')
src=acinar.sum(axis=1).to_numpy()
tar=acinar.sum(axis=0).to_numpy()
ys,scale=nodes(src,28,36,2.6)
yt,_=nodes(tar,28,36,2.6)
left,right=30.6,yt.copy()
rec(a,17,left,2,36,blue)
for i,(v,cc) in enumerate(zip(src,refcol)):
    yy=ys[i]
    ribbon(a,19,88,left,yy,v*scale,tint(cc,.6))
    rec(a,88,yy,2,v*scale,cc)
    left+=v*scale
    for j,num in enumerate(acinar.iloc[i]):
        if num:
            ribbon(a,90,163,yy,right[j],num*scale,tint(cc,.6))
            yy+=num*scale
            right[j]+=num*scale
for yi,num,k in zip(yt,tar,(0,3)):
    rec(a,163,yi,2,num*scale,orange)
    tx(a,158,yi+num*scale/2,f'Cluster {k}  ·  {num:,}',6,inkt,'right',True)
for x,l,c,n in zip([0,63,133],['α','Acinar','Other'],refcol,src):
    rec(a,x,80.6,4.9,4.9,c)
    tx(a,x+7,83,f'{l}  {n:,}',6)
tx(a,0,92,'Clusters 0 and 3',5.8,muted)
tx(a,187,92,f'{src.sum():,} cells',5.8,muted,'right')

a=panel('a4',3,116,294,62)
for j,(ds,g) in enumerate(links.groupby('dataset_id',sort=True)):
    x=152*j
    tx(a,x,13,A.DATASETS[ds],6.1,inkt,b=True)
    tx(a,x+142,13,f'{len(g)} pairs',5.8,muted,'right')
    ids=sorted(set(g.cluster_i)|set(g.cluster_j))
    xp=np.linspace(x+2.4,x+138.5,len(ids))
    assert ids==list(range(len(ids)))
    for i,xx in enumerate(xp):tx(a,xx,35,i,5.55,inkt,'center')
    for side,c,method in [(-1,blue,ai),(1,orange,gp)]:
        rail=35+4.6*side
        ln(a,xp[0],rail,xp[-1],rail)
        same=g[g[method+'_same']]
        linked=set(same.cluster_i)|set(same.cluster_j)
        for row in same.itertuples():
            l,r=xp[row.cluster_i],xp[row.cluster_j]
            theta=np.linspace(0,np.pi,64)
            height=2+10*np.sqrt((r-l)/136.1)
            a.plot((l+r)/2-(r-l)*np.cos(theta)/2,rail+side*height*np.sin(theta),lw=.55,c=c,alpha=.9)
        for i,xx in enumerate(xp):dot(a,xx,rail,c if i in linked else rule,'o' if side==-1 else 's',1.65)
        tx(a,x if side<0 else x+142,57.8,f'{method}  {len(same)}',6,c,'left' if side<0 else 'right',True)

a=panel('a5',304,116,180,62)
tx(a,180,3.7,'Clusters (%)',5.8,muted,'right')
for x,(lbl,n,mat) in zip([22,113],A.rank_transitions(frame)):
    tx(a,x+17.6,13,f'{lbl} · {n}',5.95,inkt,'center',True)
    for (i,j),num in np.ndenumerate(mat):
        rec(a,x+3.48*j,18+3.48*i,3.42,3.42,tint(teal,np.sqrt(num/n)) if num else '#F1F5F5')
    for rank in (1,5,10):
        coord=(rank-.5)*3.48
        tx(a,x-2,18+coord,rank,5.55,muted,'right')
        tx(a,x+coord,57.3,rank,5.55,muted,'center')
tx(a,2.8,35.3,ai+' rank',5.8,blue,'center',True,rotation=90,rotation_mode='anchor')
tx(a,84.9,57.3,gp+' rank',5.6,orange,'center',True)
for i in range(51):rec(a,159,18+34.8*i/51,5.2,.73,tint(teal,1-i/50))
for q in (100,25,0):tx(a,166,18+34.8*(1-np.sqrt(q/100)),q,5.55,muted)

head(185,'B','Theoretical upper bounds on reference agreement','Observed reference distributions in b2 and b3')
a=panel('b1',3,195,177,114)
tx(a,177,3.65,'0–100%',5.9,muted,'right')
rates=A._bounds(tables)
for k,(ds,(f,p,q)) in enumerate(zip(A.DATASETS.values(),rates[:-1])):
    x=61*(k%3)
    y=13+27*(k//3)
    tx(a,x,y,ds,6.15,inkt,b=True)
    for j,(v,col) in enumerate(zip((p,q),mc)):
        yy=y+6+4*j
        ln(a,x,yy,x+53,yy,rule,.6)
        ln(a,x,yy,x+.53*v,yy,col,1)
        dot(a,x+.53*v,yy,col,'os'[j],2.8)
    ln(a,x+.53*f,y+3.5,x+.53*f,y+12.1,teal,1.1)
    if p==f==q:tx(a,x,y+16.6,f'All  {f:.1f}%',5.9,teal)
    else:
        for j,(v,c) in enumerate(zip((f,p,q),(teal,blue,orange))):
            tx(a,x+18*j,y+16.6,f'{v:.1f}',5.9,c,b=True)
ln(a,0,90,177,90)
for j,(lbl,c,v) in enumerate(zip(('Fixed clusters',ai,gp),(teal,blue,orange),rates[-1])):
    tx(a,j*61,96,lbl,6.15,c,b=True)
    tx(a,j*61,106,f'{v:.2f}%',7.7,c,b=True)
tx(a,177,106,'Pooled',5.6,muted,'right')

a=panel('b2',187,195,190,114)
labels={'beta':'β','alpha':'α','ductal':'Ductal','acinar':'Acinar','CD4 Memory T':'CD4 memory T','CD4 Naive T':'CD4 naive T'}
tx(a,136,3.65,'0',5.65,muted,'right')
for i in range(50):rec(a,138+i*.68,1.65,.69,4,tint(teal,.04+.96*i/49))
tx(a,174,3.65,'100%',5.65,muted)
for j,ds in enumerate(('D023','D039')):
    m=A._composition(tables,ds)
    y=14+j*51
    tx(a,0,y,A.DATASETS[ds],6.1,inkt,b=True)
    for i,l in enumerate(m.index):tx(a,0,y+8.6+6.85*i,labels.get(l,l),5.85)
    for i,k in enumerate(m.columns):
        x=48+i*8.26
        selected=int(k) in A.FOCAL[ds]
        tx(a,x+4,y,k,5.75,teal if selected else muted,'center',selected)
        if selected:ln(a,x+.75,y+3.55,x+7.25,y+3.55,teal,.8)
        for r,v in enumerate(m[k]):rec(a,x,y+5.25+r*6.85,8,6.55,tint(teal,.04+.96*v))
tx(a,0,110,'Underlined numbers mark clusters in a3 and c1.',5.65,muted)

a=panel('b3',384,195,100,114)
curves=A._purity_curves(tables)
tx(a,0,13,'Cumulative cells (%)',6,muted)
for i,ds in enumerate(('D023','D039','D032')):
    y=40+i*27
    ln(a,13,y-21,13,y)
    ln(a,13,y,97,y)
    tx(a,11,y-20,'100',5.55,muted,'right')
    tx(a,11,y,'0',5.55,muted,'right')
    for key in [k for k in curves if k!=ds]+[ds]:
        xx,yy=curves[key]
        a.step(13+xx*84,y-yy*21,where='post',c=teal if key==ds else '#C2CFD3',lw=1.1 if key==ds else .4)
    tx(a,17,y-17,A.DATASETS[ds],5.85,inkt,b=True)
for p in (0,50,100):tx(a,13+.84*p,99,p,5.55,muted,'center')
tx(a,55,109,'Cluster purity (%)',6,muted,'center')

a=panel('b4',3,312,481,45)
for k,m in enumerate((ai,gp)):tx(a,0,22+15*k,m,6.15,mc[k],b=True)
scale=.121
for x,ds in zip([47,222],('D023','D039')):
    tx(a,x,12,A.DATASETS[ds],6.1,inkt,b=True)
    for i,m in enumerate((ai,gp)):
        s=loss.loc[(loss.dataset_id==ds)&(loss.method==m)].set_index('cluster').attainable_matches_lost
        y=22+15*i
        xx=x
        for j,k in enumerate(('3','12') if ds=='D023' and not i else ('5',) if ds=='D023' else ('7','9','8','12','13') if i else ()):
            w=scale*s[k]
            rec(a,xx,y-7,w-.45,14,tint(mc[i],.14+.14*(j%2)))
            tx(a,xx+w/2,y-3.1,'C'+k,5.65,mc[i],'center',True)
            tx(a,xx+w/2,y+3.1,s[k],5.65,inkt,'center')
            xx+=w
        tx(a,xx+3,y,f'{s.sum():,}',6.15,mc[i],b=True)
        if ds=='D039' and i:
            total=s[['7','9']].sum()
            ln(a,x,29,x+scale*total,29,orange,.8)
            tx(a,x+scale*total/2,24,f'C7 + C9  ·  {total:,} ({total/s.sum():.1%})',5.7,orange,'center',True)
ln(a,388,4,388+500*scale,4,muted,1.2)
tx(a,481,4,'500 cells',5.85,muted,'right')


head(363,'C','IFNB monocyte clusters','4 clusters    ·    5,518 cells    ·    2 naming workflows')
a=panel('c1',3,374,335,98)
tot=counts.sum(axis=1)
sy,scale=nodes(counts.sum(axis=0),34,29,7)
cur=sy.copy()
for j,(v,c) in enumerate(zip(counts.sum(axis=0),refcol)):
    rec(a,33,sy[j],2,scale*v,c)
    tx(a,30,sy[j]+scale*v/2,A.REFERENCE[j],5.65,inkref[j],'right')
tx(a,84,14,'Cluster',5.85,muted,'center')
for j,(label,col) in enumerate(zip(['CD14','CD16','Other'],inkref)):tx(a,112+j*22,14,label,6,col,'center',True)
for j,(m,c) in enumerate(zip((ai,gp),mc)):tx(a,176+j*92,14,m,6.25,c,b=True)
for i,(k,n) in enumerate(zip(A.CLUSTERS,tot)):
    y=26+i*19
    yy=y-scale*n/2
    ang=-90
    for j,c in enumerate(refcol):
        num=counts[i,j]
        h=num*scale
        ribbon(a,35,74,cur[j],yy,h,tint(c,.68))
        rec(a,74,yy,1.4,h,c)
        yy+=h
        cur[j]+=h
        a.add_patch(Wedge((84,y),6.3,ang,ang+360*num/n,width=1.8,ec='none',fc=c))
        ang+=360*num/n
        tx(a,112+j*22,y,f'{num:,}',6.15,inkref[j],'center',num>n/2)
    tx(a,84,y,k,5.85,inkt,'center',True)
    tx(a,84,y+9.4,f'{n:,}',5.55,muted,'center')
    for j,c in enumerate(mc):
        tx(a,176+j*92,y,names[i,j].rstrip(),6.35,c)
    if i<3:ln(a,99,y+9.5,335,y+9.5)
a=panel('c2',345,374,139,98)
for j,c in enumerate(mc):tx(a,13+88*j,14,(ai,gp)[j],6,c,b=True)
for i,g in enumerate(genes[0]):
    k=genes[1].index(g)
    y=22+7.15*i
    z=22+7.15*k
    tx(a,0,y,i+1,5.55,muted)
    tx(a,13,y,g,5.9,blue,italic=True)
    tx(a,101,z,g,5.9,orange,italic=True)
    ln(a,47,y,96,z,teal if i!=k else rule,.67)
    dot(a,47,y,blue)
    dot(a,96,z,orange,'s')
tx(a,0,95,'10 shared genes  ·  6 changed rank',5.85,muted)
a=panel('c3',3,478,265,58)
pools=A._name_pools(counts,names)
for j,c in enumerate(refcol):
    rec(a,138+j*34,10,4.5,4.5,c)
    tx(a,145+j*34,12.25,('CD14','CD16','Other')[j],5.75,inkref[j])
tx(a,265,12.25,'Cells',5.85,muted,'right')
tx(a,0,12.25,'Method',5.85,muted)
tx(a,44,12.25,'Name',5.85,muted)
for i,row in pools.iterrows():
    c=blue if i<3 else orange
    y=21+10.4*i
    if i in (0,3):tx(a,0,y,row.method,6,c,b=True)
    tx(a,44,y,row.raw_emitted_name.rstrip(),6,c)
    x=138
    for j,t in enumerate(A.REFERENCE):
        w=row[t]*100/row.n_cells
        rec(a,x,y-3.35,w,6.7,refcol[j])
        x+=w
    tx(a,265,y,f'{row.n_cells:,}',6,inkt,'right')
ln(a,0,47,265,47)
a=panel('c4',275,478,209,58)
_,g=A._minority_types(tables,counts,names)
for i,k in enumerate(('0','1')):
    tx(a,69+80*i,13,f'C{k}  ·  {g[k].sum()} cells',6.1,inkt,'center',True)
    for j,(label,num) in enumerate(g[k].items()):
        y=22+j*10
        x=105
        w=num*2.55
        if not i:tx(a,0,y,label,5.8)
        rec(a,x if i else x-w,y-3,w,6,'#436579' if i else '#768D9B')
        tx(a,x+(w+3)*(1 if i else -1),y,num,6,inkt,'left' if i else 'right')
ln(a,105,18,105,56,inkt,.6)

rows=[['a1','a2','a3'],['a4','a5'],['b1','b2','b3'],['c1','c2'],['c3','c4']]
fig.canvas.draw()
for group in rows:
    anchors=[panels[k].texts[0] for k in group]
    assert all(x.get_text()==k for x,k in zip(anchors,group))
    offsets=[x.get_transform().transform(x.get_position())[1] for x in anchors]
    assert np.ptp(offsets)<.05
fig.savefig(root/'Figure_5.pdf',metadata={'CreationDate':None})
fig.savefig(root/'Figure_5.svg',metadata={'Date':None})
fig.savefig(root/'Figure_5.png',dpi=600)
plt.close(fig)
