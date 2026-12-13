"""Rebuild the matched classification and fixed-cluster comparisons."""
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.path import Path as Curve
from matplotlib.patches import PathPatch,Rectangle,Polygon
import evidence as E
from evidence import root
qa=root/'qa'
qa.mkdir(exist_ok=True)
W,H=172*72/25.4,190*72/25.4
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
 'svg.fonttype':'none','pdf.fonttype':42,'font.size':6.1,'svg.hashsalt':'fig2','savefig.facecolor':'white',
 'axes.linewidth':.5,'legend.frameon':False,'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(W/72,H/72),dpi=300,facecolor='white')
ink,sub,line='#142F42','#40576A','#C9D7E0'
blue,orange,teal,red='#203F91','#A44506','#00796B','#992044'
both,wrong='#A7CFC5','#53687A'
gains=['#97B6D1',red,teal,wrong]
foldcl=['#C1DAED','#8DB4D4','#5486B0','#345A91','#1B375F']
bandcl=['#356190','#597E90','#527470','#35645F','#81729B','#714770','#995A10','#AA482E']
def text(ax,x,y,v,s=5.9,c=ink,ha='left',b=False):
 return ax.text(x,y,str(v),color=c,fontsize=s,fontweight='bold' if b else 'normal',va='center',ha=ha,clip_on=False,zorder=10)
def rect(ax,x,y,w,h,c):
 ax.add_patch(Rectangle((x,y),w,h,ec='none',fc=c,clip_on=False))
def rule(ax,x,y,u,v,c=line,l=.4,ls='-'):
 ax.plot([x,u],[y,v],lw=l,ls=ls,color=c,solid_capstyle='butt',clip_on=False,zorder=0)
def ribbon(ax,x0,x1,y0,y1,h,c,alpha=.85):
 mid=(x0+x1)/2
 path=Curve([(x0,y0),(mid,y0),(mid,y1),(x1,y1),(x1,y1+h),(mid,y1+h),(mid,y0+h),(x0,y0+h),(x0,y0)],[1,4,4,4,2,4,4,4,79])
 ax.add_patch(PathPatch(path,fc=c,ec='none',alpha=alpha,clip_on=False))
def shade(c,r):
 return 1-(1-np.array(to_rgb(c)))*r
def heading(y,k,lab,num):
 for x,t,size,c,h,b in [(3,k,9.6,blue,'left',True),(15,lab,8.5,ink,'left',True),(484,num,6.3,sub,'right',False)]:
  fig.text(x/W,1-(y+5)/H,t,fontsize=size,ha=h,weight='bold' if b else 'normal',va='center',color=c)
 fig.lines.append(mpl.lines.Line2D([3/W,484/W],[1-(y+11)/H]*2,transform=fig.transFigure,lw=.48,color='#95B5C7'))
panels={}
def panel(k,x,y,w,h,extra=''):
 a=fig.add_axes([x/W,1-(y+h)/H,w/W,h/H],label=k)
 a.set(xlim=(0,w),ylim=(h,0));a.axis('off')
 text(a,0,4,k,6.9,blue,b=True)
 text(a,11,4,E.matrix.set_index('panel_id').loc[k,'visible_panel_title_or_label'],6.65,b=True)
 if extra:text(a,w,4,extra,5.8,sub,'right')
 panels[k]=a
 return a
nice={'Baron_mouse':'Mouse Baron','B_cell':'B cell','T_cell':'T cell','activated_stellate':'Act. stellate','quiescent_stellate':'Qui. stellate',
'immune_other':'Other immune','beta':'β','delta':'δ','alpha':'α','gamma':'γ','CD4+/CD25 T Reg':'CD4 Treg','CD4+/CD45RO+ Memory':'CD4 memory T',
'CD4+/CD45RA+/CD25- Naive T':'CD4 naïve T','CD4+ T Helper2':'CD4 Th2','CD14+ Monocyte':'CD14 Mono','CD19+ B':'CD19 B',
'CD56+ NK':'CD56 NK','CD8+/CD45RA+ Naive Cytotoxic':'CD8 naïve T','CD8+ Cytotoxic T':'CD8 cytotoxic T',
'CD4 Naive T':'CD4 naïve T','CD4 Memory T':'CD4 memory T','T activated':'Activated T','B Activated':'Activated B'}
def name(t):return nice.get(t,t)
heading(0,'A','Individual predictions of ACTINN and CellTypist','8 datasets   ·   6,785 matched cells')
a=panel('a1',3,15,245,83,'One square per cell')
n=E.folds.sum(axis=1).to_numpy()
dst=E.folds.sum(axis=0).to_numpy()
h=np.maximum(7.9,np.ceil(n/129)*.7)
gap=(71-h.sum())/7
top=11+np.r_[0,np.cumsum(h[:-1]+gap)]
scale=.8*min(h/n)
fg=(71-sum(dst)*scale)/4
pos=11+np.r_[0,np.cumsum(dst[:-1]*scale+fg)]
for j,(nr,yc) in enumerate(zip(dst,pos)):
 rect(a,200,yc,2.7,nr*scale,foldcl[j])
 text(a,206,yc+nr*scale/2,f'Fold {j+1}',5.8,ink)
 text(a,245,yc+nr*scale/2,f'{nr:,}',5.8,ink,'right',True)
for i,d in enumerate(E.ds):
 y=top[i]+h[i]/2
 text(a,0,y,name(d),5.85)
 g=E.x[E.x.dataset==d].sort_values(['fold','cell_id'])
 j=np.arange(len(g))
 a.scatter(42+(j%129)*.82,y+(j//129-j.max()//129*.5)*.7,c=np.array(foldcl)[g.fold.values-1],marker='s',s=.64**2,lw=0)
 t=y-scale*n[i]/2
 rect(a,150,t,1.7,n[i]*scale,bandcl[i])
 for j,v in enumerate(E.folds.loc[d]):
  ribbon(a,151.7,200,t,pos[j],v*scale,bandcl[i],.61)
  t+=v*scale;pos[j]+=v*scale
a=panel('a2',255,15,229,83,'F1 contours   0.50 and 0.80')
a.text(3,45,'Precision (%)',ha='center',va='center',fontsize=6,color=sub,rotation=90,rotation_mode='anchor')
for j,(m,l,clr,mk) in enumerate([('actinn','ACTINN',blue,'o'),('raw','CellTypist',orange,'D')]):
 all_types=E.A2[E.A2.method.eq(m)]
 t=all_types[all_types.calls.gt(0)]
 assert len(all_types)==64 and len(t)==(62,64)[j] and t.precision.notna().all()
 x0=25+j*109
 text(a,x0+44,14,f'{l}   ·   {len(t)} pairs',6.05,clr,'center',True)
 for xt in [0,.5,1]:
  x=x0+xt*88
  y=65-xt*44
  text(a,x,71,int(xt*100),5.65,sub,'center')
  if not j:text(a,x0-5,y,int(xt*100),5.65,sub,'right')
  rule(a,x,20,x,65,line,.33);rule(a,x0,y,x0+88,y,line,.33)
 text(a,x0+44,79,'Recall (%)',6,sub,'center')
 for f in [.5,.8]:
  r=np.linspace(f/(2-f),1,120)
  a.plot(x0+88*r,65-44*f*r/(2*r-f),color='#718694',lw=.49,ls=(0,(2,1.5)))
 a.scatter(x0+88*t.recall,65-44*t.precision,s=4+.042*t.n,marker=mk,color=clr,edgecolors='white',lw=.23,alpha=.74,zorder=3)
def split(a,xx,yy,w,h,ra,rb):
 for corner,v,c in [([(0,0),(1,0),(0,1)],ra,blue),([(1,0),(0,1),(1,1)],rb,orange)]:
  a.add_patch(Polygon([(xx+u*w,yy+t*h) for u,t in corner],ec='none',fc=shade(c,.05+.95*v),clip_on=False))
for k,ix,(order,(ma,mb)),num in [('a3',3,E.a3,'378 cells'),('a4',178,E.a4,'518 cells')]:
 a=panel(k,ix,104,168,108,num)
 n=len(order);pw=109/n;ph=84/n
 for i,t in enumerate(order):
  text(a,54,12+(i+.5)*ph,name(t),5.7,ink,'right')
  text(a,2,12+(i+.5)*ph,i+1,5.55,sub)
  text(a,58+(i+.5)*pw,100,i+1,5.6,sub,'center')
  for j in range(n): split(a,58+j*pw,12+i*ph,pw-.24,ph-.21,ma[i,j],mb[i,j])
a=panel('a5',353,104,131,108)
text(a,90,15,'ACTINN',5.65,blue,'center',True)
text(a,117,15,'CellTypist',5.65,orange,'center',True)
for i,d in enumerate(['Silver','IFNB']):
 y=15+i*44
 text(a,0,y,d,6.2,b=True)
 for j,r in enumerate(E.A5[E.A5.dataset==d].itertuples()):
  v=y+11+j*10.5
  text(a,0,v,name(r.truth),5.85)
  for off,c,n,xp in [(-3,blue,r.actinn,90),(.45,orange,r.raw,117)]:
   rect(a,44,v+off,n*.71,2.65,c)
   text(a,xp,v,n,6,c,'center',True)
 if i==0:rule(a,0,53,131,53)
def tag(x,y,t,c=ink,s=5.85,b=False):
 fig.text(x/W,1-y/H,t,ha='left',va='center',color=c,fontsize=s,fontweight='bold' if b else 'normal')
tag(3,214,'Rows   Reference',ink,5.9,True);tag(58,214,'Columns   Call (row ID)',ink,5.9,True)
tag(139,214,'Upper left   ACTINN',blue,5.95,True);tag(202,214,'Lower right   CellTypist',orange,5.95,True)
tag(282,214,'Within reference type',sub)
tag(344,214,'0%',sub)
for j in range(6):split(a,5+j*9,106.8,8.7,6.4,j/5,j/5)
tag(415,214,'100%',sub)
pair_counts = E.x.pair.value_counts().reindex(range(4), fill_value=0).to_numpy()
incorrect = pair_counts[1:].sum()
heading(221,'B','Paired errors and their destinations',f'{incorrect:,} cells with at least one error')
def pairflow(a,arr,xl,xr,y,h,colors,node,sep):
 ar=np.array(arr).reshape((2,2))
 unit=h/ar.sum()
 left=ar.sum(axis=1);right=ar.sum(axis=0)
 l=[y,y+unit*left[0]+sep];r=[y,y+unit*right[0]+sep]
 for j in [0,1]:
  rect(a,xl-2.1,l[j],2.1,unit*left[j],node[j])
  rect(a,xr,r[j],2.1,unit*right[j],orange if node[j]==blue else node[j])
 for i,j in np.ndindex(2,2):
  ht=ar[i,j]*unit
  if ht:ribbon(a,xl,xr,l[i],r[j],ht,colors[2*i+j],.91)
  l[i]+=ht;r[j]+=ht
a=panel('b1',3,236,112,76,f'{incorrect:,} cells')
text(a,2,15,'ACTINN',6,blue,b=True);text(a,110,15,'CellTypist',6,orange,'right',True)
pairflow(a,[0,*pair_counts[1:]],27,85,22,35,[both,blue,orange,wrong],[blue,wrong],4)
for x,ha,arr in [(22,'right',[pair_counts[1],incorrect-pair_counts[1]]),(90,'left',[pair_counts[2],incorrect-pair_counts[2]])]:
 for j,v in enumerate(arr):
  text(a,x,23+22*j,['Correct','Wrong'][j],5.55,sub,ha)
  text(a,x,30+22*j,v,6.15,ink,ha,True)
text(a,56,51.6,str(pair_counts[3]),6.2,'white','center',True)
text(a,56,69,f'{pair_counts[0]:,} correct for both',6,sub,'center')
a=panel('b2',122,236,89,76)
for j,(v,c) in enumerate(zip(E.B2.cells,[both,blue,orange,wrong])):
 x=35+j*15.2
 h=v*.112
 rect(a,x-5,48-h,10,h,c);text(a,x,43-h,v,5.75,ink,'center',True)
 for i,on in enumerate([(j//2)==0,(j%2)==0]):
  a.scatter([x],[55+i*8],s=7,color=([blue,orange][i] if on else '#DBE4E8'),lw=0)
 if j==0:rule(a,x,55,x,63,sub,.55)
text(a,89,4,'518 cells',5.55,sub,'right')
text(a,0,55,'ACTINN',5.7,blue,b=True);text(a,0,63,'CellTypist',5.7,orange,b=True)
text(a,0,72,'Coloured dot = correct',5.65,sub)
a=panel('b3',218,236,266,76,'Four leading routes per classifier')
slab={'CD4+/CD25 T Reg':'Treg','CD4+/CD45RO+ Memory':'CD4 mem.','CD4+/CD45RA+/CD25- Naive T':'CD4 naïve','CD8+ Cytotoxic T':'CD8 cyt.','Dendritic':'DC','CD14+ Monocyte':'CD14 Mono'}
for j,(m,t) in enumerate(E.b3.items()):
 dx=j*137
 c=[blue,orange][j]
 text(a,dx+64,15,['ACTINN','CellTypist'][j],6.1,c,'center',True)
 text(a,dx+37,15,'Ref.',5.55,sub,'right');text(a,dx+92,15,'Call',5.55,sub)
 tab=t.unstack(fill_value=0)
 tab=tab.loc[tab.sum(axis=1).sort_values(ascending=False,kind='stable').index,tab.sum(axis=0).sort_values(ascending=False,kind='stable').index]
 scale=35/t.sum()
 def anchors(vals,labs,xp,sign):
  starts=[];v=21
  for n,lab in zip(vals,labs):
   starts.append(v)
   rect(a,xp-1,v,2,n*scale,sub)
   text(a,xp+2.8*sign,v+n*scale/2,slab[lab]+' '+str(n),5.6,ink,'right' if sign<0 else 'left')
   v+=n*scale+3
  return starts
 left=anchors(tab.sum(axis=1),tab.index,dx+40,-1)
 right=anchors(tab.sum(axis=0),tab.columns,dx+89,1)
 for i,k in np.ndindex(tab.shape):
  h=tab.iloc[i,k]*scale
  if h:ribbon(a,dx+41,dx+88,left[i],right[k],h,shade(c,1-i*.17))
  left[i]+=h;right[k]+=h
 text(a,dx+64,71,f'{t.sum()} of {(E.L[m]!=E.L.truth).sum()} errors',5.85,c,'center',True)
a=panel('b4',3,316,220,87,f'{len(E.I):,} cells    {E.I.pair.eq(1).sum()} ACTINN only, {E.I.pair.eq(2).sum()} CellTypist only')
t=E.I.truth.value_counts()
for j,co in enumerate([t.iloc[:4],t.iloc[4:]]):
 xx=[48,163][j]; nc=[56,50][j]; pitch=1.105
 heights=np.maximum(6.4,np.ceil(co.to_numpy()/nc)*pitch)
 gap=(63.4-heights.sum())/(len(heights)-1)
 assert gap>0
 tops=11+np.r_[0,np.cumsum(heights[:-1]+gap)]
 for i,lab in enumerate(co.index):
  y=tops[i]+.5*heights[i]
  text(a,xx-3,y,name(lab),5.68,ink,'right')
  r=E.I[E.I.truth.eq(lab)].sort_values(['pair','cell_id'],kind='stable')
  idx=np.arange(len(r))
  a.scatter(xx+(idx%nc)*pitch,y+(idx//nc-(idx.max()//nc)*.5)*pitch,s=.94**2,marker='s',c=np.array([both,blue,orange,wrong])[r.pair],lw=0)
for xp,lab,c in zip([0,51,110,171],['Both correct','ACTINN only','CellTypist only','Both wrong'],[both,blue,orange,wrong]):
 rect(a,xp,80,4,4,c);text(a,xp+6,82,lab,5.65,sub)
a=panel('b5',230,316,123,87)
for xp,c,lab in [(78,blue,'ACTINN'),(108,orange,'CellTypist')]:text(a,xp,15,lab,5.65,c,'center',True)
for i,r in enumerate(E.B5.itertuples()):
 y=27+16*i
 text(a,0,y-3.2,name(r.truth),5.75,ink,b=True)
 text(a,0,y+3.5,'→ '+name(r.call),5.75,sub)
 for xp,c,v in [(78,blue,r.actinn),(108,orange,r.raw)]:
  text(a,xp,y-2,v,6,c,'center',True);rect(a,xp-12,y+3,v*.75,2.5,c)
a=panel('b6',360,316,124,87,'1,193 cells')
for i,(lab,c) in enumerate([('ACTINN',blue),('CellTypist',orange)]):
 xp=77+i*32
 text(a,xp,15,lab,5.65,c,'center',True)
 for j,(v,label) in enumerate(zip(E.b6[i],['All errors','DC → CD14 Mono','CD16 → CD14 Mono','Other routes'])):
  y=27+j*16
  if i==0:text(a,0,y-2,label,5.7,ink,b=j==0)
  text(a,xp,y-2,v,6.7 if j==0 else 6,c,'center',True)
  if j:rect(a,xp-12,y+3,v*.75,2.5,c)
rule(a,0,33,123,33)
heading(408,'C','CellTypist predictions before and after cluster voting','310 clusters   ·   6,785 cells')
a=panel('c1',3,423,123,102)
text(a,0,15,'Individual',6,sub,b=True);text(a,123,15,'Voted',6,sub,'right',True)
pairflow(a,E.c1,24,99,22,55,gains,[ink,wrong],11)
for xp,ha,u,v in [(19,'right',E.cm.sum(),(~E.cm).sum()),(104,'left',E.vm.sum(),(~E.vm).sum())]:
 text(a,xp,46,f'{u:,}',6.1,ink,ha,True)
 text(a,xp,85,v,6.1,ink,ha,True)
text(a,61.5,46,'Correct',6.3,ink,'center',True)
text(a,61.5,96,'Errors',5.9,sub,'center',True)
a=panel('c2',133,423,147,102)
a.text(3,46,'Modal reference type (%)',ha='center',va='center',fontsize=5.75,color=sub,rotation=90,rotation_mode='anchor')
x0=26;w=118
def px(v):
 if np.any(np.asarray(v) <= 0): raise ValueError('Cluster sizes must be positive.')
 return x0+np.log10(v)/np.log10(150)*w
py=lambda v:77-63*v
assert max(E.C.n)<=150
for j in [0,.25,.5,.75,1]:
 y=py(j);text(a,x0-3,y,int(j*100),5.65,sub,'right')
 rule(a,x0,y,x0+w,y,line,.4)
for j in [1,3,10,30,100]:
 x=px(j);text(a,x,83,j,5.65,sub,'center')
 rule(a,x,14,x,77,line,.35)
text(a,82,90,'Cells per cluster (log base 10)',5.8,sub,'center')
for c,mask in [('#9990B1',E.C.excess==0),('#C15804',E.C.excess>0)]:
 z=E.C[mask].sort_values('observed_errors',ascending=False)
 a.scatter(px(z.n),py(z.modal_share),s=3+1.02*z.observed_errors,alpha=.76,fc=c,ec='white',lw=.22)
for r in E.C[E.C.dataset.eq('Baron_mouse')&E.C.cluster.isin([21,22,26])].itertuples():
 x,y=px(r.n),py(r.modal_share)
 a.scatter([x],[y],s=11,fc='none',ec=ink,lw=.8,zorder=5)
 dx,dy={21:(-39,-8),22:(-10,-6),26:(-32,9)}[r.cluster]
 rule(a,x,y,x+dx+4.5,y+dy*(1-4.5/abs(dx)),ink,.5)
 text(a,x+dx,y+dy,r.cluster,5.7,ink,'center',True)
a.scatter([6],[98],marker='o',color='#C15804',lw=0,s=14)
text(a,11,98,f'{(E.C.excess>0).sum()} clusters above minimum error',5.7,sub)
a=panel('c3',287,423,197,102,'378 cells')
for k,z in E.M.groupby('cluster'):
 x=(k%8)*24.8;y=15+(k//8)*18.2
 selected=z.rare.any()
 if selected:rect(a,x-1.2,y-4,22,17.3,'#E4EBF4')
 text(a,x,y,k,5.65,ink if selected else sub,b=selected)
 rule(a,x+8,y,x+20,y,line,.46)
 for j,r in enumerate(z.sort_values(['change','cell_id']).itertuples()):
  p=x+(j%8)*2.46;q=y+3+(j//8)*2.46
  rect(a,p,q,2.1,2.1,gains[r.change])
  if r.rare:a.add_patch(Rectangle((p-.18,q-.18),2.45,2.45,fc='none',ec=ink,lw=.62))
text(a,0,87,'Outlined   3 activated stellate, 2 T cells, 2 macrophages',5.9,ink)
text(a,0,97,'Correct',5.8,ink,b=True)
text(a,28,97,'ACTINN  3/7',5.75,blue,b=True);text(a,70,97,'CellTypist raw  7/7',5.75,orange,b=True)
text(a,128,97,'CellTypist voted  0/7',5.75,red,b=True)
for xp,lab,c in zip([5,132,249,369],[f'{name}   {n:,}' for name,n in zip(['Correct both times','Correct → wrong','Wrong → correct','Wrong both times'],E.c1)],gains):
 fig.patches.append(Rectangle((xp/W,4/H),4/W,4/H,transform=fig.transFigure,fc=c,ec='none'))
 tag(xp+7,H-6,lab,ink,6,True)
rows=[['a1','a2'],['a3','a4','a5'],['b1','b2','b3'],['b4','b5','b6'],['c1','c2','c3']]
fig.canvas.draw()
for row in rows:
 tags=[panels[k].texts[0] for k in row]
 assert [t.get_text() for t in tags]==row
 assert np.ptp([t.get_transform().transform(t.get_position())[1] for t in tags])<.05
fig.savefig(root/'Figure_2.pdf',metadata={'CreationDate':None})
fig.savefig(root/'Figure_2.svg',metadata={'Date':None})
fig.savefig(root/'Figure_2.png',dpi=600)
plt.close(fig)
