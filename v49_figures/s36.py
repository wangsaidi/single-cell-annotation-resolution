"""Figures S3 and S6 from fixed benchmark records. No model inference or network access."""
from pathlib import Path
import sys, itertools, math, csv
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image
import os
root = Path(os.environ['V49_PLOT_DIR'])
src=root/'source_data'
qa=root/'qa'
out=root/'figures'
for pdir in (out,qa):pdir.mkdir(exist_ok=True)
ink='#15344D'; muted='#415F74'; line='#D7E3EB';soft='#F1F6F9'
blue='#2467A6'; teal='#087F83'; orange='#D56628'; violet='#7952A8'
orange_d='#A64412'; darkteal='#006367'
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'annotation-resolution','font.size':7,'figure.facecolor':'white',
'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.55,'axes.labelcolor':ink,
'text.color':ink,'xtick.color':muted,'ytick.color':muted,'axes.edgecolor':line,'legend.frameon':False})
W=178/25.4*72
def canvas(h):
 global fig,H,pan
 H=h*72/25.4;fig=plt.figure(figsize=(178/25.4,h/25.4));pan=[]
def frame(x,y,w,h,k,title):
 a=fig.add_axes([x/W,(H-y-h)/H,w/W,h/H],label=k)
 a.set(xlim=(0,w),ylim=(h,0));a.set_axis_off();pan.append(a)
 t(a,1,7,k,11,ink,'left',True)
 t(a,15,7,title,8.5,ink,'left',True)
 l(a,1,16,w-1,16,line,.65)
 return a
def t(a,x,y,s,sz=7,c=ink,al='center',b=False,**kwargs):
 return a.text(x,y,str(s),fontsize=sz,color=c,ha=al,va='center',rotation_mode="anchor",fontweight='bold' if b else 'normal',clip_on=False,zorder=7,**kwargs)
def l(a,x,y,X,Y,c=line,w=.55,ls='-',z=1):
 a.plot([x,X],[y,Y],c=c,lw=w,ls=ls,solid_capstyle='butt',zorder=z)
def box(a,x,y,w,h,c,edge='none',lw=0,z=0):
 a.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor=edge,lw=lw,zorder=z))
def dot(a,x,y,c,mark='o',s=5,ec='white',lw=.4):
 a.plot([x],[y],marker=mark,ms=s,markeredgecolor=ec,markeredgewidth=lw,markerfacecolor=c,ls='none',zorder=4,clip_on=False)
def key(a,x,y,c,m,label):
 dot(a,x,y,c,m,5.4);t(a,x+6,y,label,6.9,ink,'left')
def save(n):
 fig.canvas.draw()
 stem=f'Figure_S{n}'

 fig.savefig(out/(stem+'.pdf'),metadata={'CreationDate':None})
 fig.savefig(out/(stem+'.svg'),metadata={'Date':None})
 fig.savefig(out/(stem+'.png'),dpi=600,facecolor='white',transparent=False)
 plt.close(fig)
 with Image.open(out/(stem+'.png')) as im:
  assert im.getextrema()[-1]==(255,255)
  rgb=im.convert('RGB')
 rgb.save(out/(stem+'.png'),dpi=(600,600))
datasets=['Baron','Baron_mouse','Darmanis','Silver','Zhengmix4eq','BATCH','IFNB','MARROW','PANCREAS']
def nice(k):
 return {'Baron':'Baron (human)','Baron_mouse':'Baron (mouse)'}.get(k,k)
def blocks(i):
 f=pd.read_csv(src/f'SourceData_FigS{i}.csv',keep_default_na=False,na_values=[''])
 records=[g.loc[:,g.notna().any(axis=0)] for _,g in f.groupby('panel',sort=False)]
 assert sum(map(len,records))==len(f)
 return records

def num(v,places=2):
 if abs(v)<1e-9:return '0'
 return f'{v:+.{places}f}'.replace('-','−')
def tag(a,x,y,s,ha='center',color=muted,size=6.9):
 t(a,x,y,s,size,color,ha,True)
def strip(a,x,y,width,zmin,zmax,cm,title):
 for k in range(100):
  box(a,x+k*width/100,y-2.7,width/100+.07,5.4,cm(k/99))
 t(a,x-3,y,zmin,6.5,muted,'right')
 t(a,x+width+3,y,zmax,6.5,muted,'left')
 t(a,x+width/2,y+7.5,title,6.5,ink)
pink='#9B3674'
purple='#7851AD'
slate='#C9D8E1'

def three():
 d,g,s=blocks(3)
 sets=list(d.Dataset); n=g.groupby('Dataset').Support.sum()
 cols=['Accuracy','Macro-F1','Balanced accuracy']
 tier=['<1','1–<5','5–<10','10–<25','≥25']
 measures=['Δ accuracy term','Δ BA term']
 assert len(d)==9 and len(g)==79 and n.sum()==42481 and len(s)==10
 assert np.allclose(g.Prevalence,g.Support/g.Dataset.map(n))
 assert np.allclose(g['Δ BA term'],(g['scANVI TP']-g['ACTINN TP'])/g.Support/g.K*100/9)
 assert np.allclose(g['Δ accuracy term'],(g['scANVI TP']-g['ACTINN TP'])/g.Dataset.map(n)*100/9)
 for _,row in s.iterrows():
  removed={'Baron study':['Baron','Baron_mouse'],'None':[]}.get(row.Omitted,row.Omitted.split(' + '))
  assert np.allclose(d[~d.Dataset.isin(removed)][cols].mean().values,row.iloc[-3:].to_numpy(float))
 q=g.pivot_table(index='Dataset',columns='Stratum',values='Δ BA term',aggfunc='sum').loc[sets,tier]
 assert q.isna().sum().sum()==12
 assert np.allclose(q.sum(axis=1)*9,d['Balanced accuracy'])
 q.to_csv(src/'SourceData_FigS3_contributions.csv')
 h=g.groupby('Stratum')[measures].sum().loc[tier]
 assert np.allclose(h.sum(),d[cols].mean().iloc[[0,2]])
 rare=g.loc[g.Prevalence<.01].copy()
 assert len(rare)==14 and sum(rare.Support)==398 and sum(rare['Δ recall']>0)==12
 assert np.array_equal(rare[['ACTINN TP','scANVI TP']].sum().values,[323,379])
 canvas(166.5)
 a=frame(3,3,309,174,'a','scANVI minus ACTINN')
 b=frame(322,3,179,174,'b','Contribution to balanced accuracy')
 c=frame(3,188,276,279,'c','Recall for types below 1% prevalence')
 dd=frame(290,188,211,106,'d','Weighting by prevalence or type')
 e=frame(290,303,211,164,'e','Sensitivity to dataset omissions')
 fmt=[(blue,'o','Acc.'),(purple,'D','Macro-F1'),(orange,'s','BA')]
 key(a,131,7,blue,'o','Accuracy');key(a,185,7,purple,'D','Macro-F1');key(a,237,7,orange,'s','Balanced accuracy')
 tag(a,2,27,'Dataset','left');tag(a,77,27,'Cells','right')
 tag(a,139,27,'Difference (pp)')
 pos=[219,255,292]
 for x,(co,m,na) in zip(pos,fmt):tag(a,x,27,na,color=co if co!=orange else orange_d)
 X=lambda v:88+(v+4)*4.55
 for val in range(-4,21,4):
  l(a,X(val),36,X(val),156,muted if val==0 else line,.55)
  t(a,X(val),165,str(val).replace('-','−'),6.55,muted)
 cm=LinearSegmentedColormap.from_list('ba',['#166092','#A9D1E5','#F5F7F7','#F5B689','#AE4319'])
 for j,label in enumerate(tier):tag(b,19+j*35.4,27,label+'%')
 for j,k in enumerate(sets):
  y=42+j*13.25
  if not j%2:box(a,1,y-6.55,307,13.1,soft)
  t(a,2,y,nice(k),6.9,ink,'left')
  t(a,77,y,f'{int(n[k]):,}',6.75,muted,'right')
  vals=d.loc[d.Dataset==k,cols].iloc[0].to_numpy()
  l(a,X(min(vals)),y,X(max(vals)),y,'#829FB1',1.15)
  for idx,(v,x,(co,m,na)) in enumerate(zip(vals,pos,fmt)):
   yy=y+3.1*(idx-1)
   l(a,X(v),y,X(v),yy,co,.65)
   dot(a,X(v),yy,co,m,4.5)
   t(a,x,y,num(v),6.8,co if idx!=2 else orange_d)
  for idx,label in enumerate(tier):
   v=q.loc[k,label];x=19+35.4*idx
   if pd.isna(v):
    box(b,x-17.1,y-5.9,34.2,11.8,'#E2E9EE')
    t(b,x,y,'–',7,muted)
   else:
    col=cm(.5+v/3.2)
    box(b,x-17.1,y-5.9,34.2,11.8,col)
    t(b,x,y,num(v,3 if abs(v)<.005 else 2),6.6,'white' if v>1.15 else ink,'center',abs(v)>1)
 l(b,1,34,178,34,line,.5)
 strip(b,105,165,47,'−1.6','+1.6',cm,'')
 t(b,3,165,'–  No type in stratum',6.65,muted,'left')
 t(b,178,165,'pp',6.55,muted,'right')
 key(c,184,7,blue,'o','ACTINN');key(c,231,7,pink,'s','scANVI')
 tag(c,2,27,'Reference type','left')
 for x,lab in [(100,'Cells'),(129,'TP'),(153,'TP'),(201,'Recall (%)'),(258,'BA (pp)')]:
  tag(c,x,27,lab,color=blue if x==129 else pink if x==153 else muted)
 y=41
 aliases={'epsilon':'Epsilon','immune_other':'Other immune','schwann':'Schwann','activated_stellate':'Activated stellate','B_cell':'B cell','t_cell':'T cell','T_cell':'T cell','pDC':'pDC','Eryth':'Eryth','Plasmacytoid dendritic cell':'Plasmacytoid DC'}
 for dataset in ['Baron','Baron_mouse','BATCH','IFNB']:
  sub=rare.loc[rare.Dataset==dataset].sort_values('Δ BA term',ascending=False)
  box(c,1,y-5.65,274,11.3,'#DFEBF1')
  t(c,3,y,nice(dataset),7,ink,'left',True)
  t(c,100,y,int(sub.Support.sum()),6.9,muted,'center',True)
  for off,v in enumerate(['ACTINN TP','scANVI TP']):t(c,129+24*off,y,int(sub[v].sum()),6.9,blue if not off else pink,'center',True)
  t(c,258,y,num(sub['Δ BA term'].sum(),3),6.8,ink,'center',True)
  y+=12.4
  for _,u in sub.iterrows():
   lbl=u['Reference category'];lbl=aliases.get(lbl,lbl.capitalize())
   t(c,4,y,lbl,6.85,ink,'left')
   t(c,100,y,int(u.Support),6.85,muted)
   a0=u['ACTINN TP'];a1=u['scANVI TP']
   for off,v in enumerate([a0,a1]):t(c,129+24*off,y,int(v),6.85,blue if not off else pink)
   x1=170+63*a0/u.Support;x2=170+63*a1/u.Support
   l(c,170,y,233,y,'#DFE9EC',.75)
   l(c,x1,y-1.3,x2,y+1.3,'#6D889A',1)
   dot(c,x1,y-1.3,blue,'o',4.55)
   dot(c,x2,y+1.3,pink,'s',4.4)
   t(c,258,y,num(u['Δ BA term'],3),6.9,orange_d if a1>a0 else blue if a0>a1 else ink)
   y+=12.4
 for v in (0,50,100):t(c,170+v*.63,266,v,6.5,muted)
 t(c,3,266,'TP, correctly identified cells',6.65,muted,'left')
 tag(dd,1,27,'Freq. (%)','left');tag(dd,43,27,'Pairs');tag(dd,69,27,'Cells')
 tag(dd,106,27,'Acc.',color=blue);tag(dd,136,27,'BA',color=orange_d);tag(dd,182,27,'pp')
 for j,label in enumerate(tier):
  y=40+j*14.1
  if not j%2:box(dd,0,y-6.95,211,13.9,soft)
  sub=g[g.Stratum==label]
  t(dd,2,y,label,6.75,ink,'left')
  t(dd,43,y,len(sub),6.85,muted)
  t(dd,83,y,f'{int(sub.Support.sum()):,}',6.85,muted,'right')
  l(dd,166,y-6.5,166,y+6.5,'#85A2B2',.56)
  for j2,(val,color) in enumerate(zip(h.loc[label],[blue,orange])):
   xx=166+val*13
   box(dd,min(166,xx),y-4.7+5.3*j2,abs(xx-166),4.0,color,z=2)
   t(dd,106+30*j2,y,num(val),6.9,color if j2==0 else orange_d,'center',j==0)
 tag(e,2,28,'Omitted','left')
 tag(e,207,7,'pp','right')
 for i,(co,mark,lab)in enumerate(fmt):tag(e,89+48*i,28,lab,color=co if i!=2 else orange_d)

 for j,(_,u) in enumerate(s.iterrows()):
  y=42+j*12.75
  lab={'Baron study':'Both Baron','Darmanis + PANCREAS':'Darmanis + PANCREAS'}.get(u.Omitted,u.Omitted)
  t(e,2,y if j<9 else y+1,lab if j<9 else 'Darmanis +\nPANCREAS',6.75 if j<9 else 6.1,ink,'left',j in [0,1])
  for idx,val in enumerate(u.iloc[-3:]):
   x=89+48*idx
   co=fmt[idx][0]
   bgcolor=mpl.colors.to_rgb(co)
   mag=.075+abs(val)/7*.36
   box(e,x-23,y-5.8,46,11.6,tuple(1-mag*(1-v)for v in bgcolor))
   t(e,x,y,num(val),6.95,ink,'center',j in [0,1])
 save(3)

def six():
 f=blocks(6)[0]
 types=pd.read_csv(src/'SourceData_FigS6_types.csv')
 names=['AUCell','scGate'];colors=[blue,orange]
 assert len(f)==18 and len(types)==158 and not types.duplicated(['Dataset','Method','Category']).any()
 assert np.allclose(f.Excess,f.Observed-f.Expected) and np.allclose(f.breadth,100*f['Mean size']/f.K)
 order=['Baron','Baron_mouse','BATCH','Darmanis','IFNB','MARROW','PANCREAS','Silver','Zhengmix4eq']
 groups=[f[f.Method==m].set_index('Dataset').loc[order] for m in names]
 for m,g in zip(names,groups):
  assert g.N.sum()==42481
  z=types[types.Method==m].groupby('Dataset').agg(n=('Support','sum'),u=('TP','sum'),all_in=('Contained','sum'),count=('Category','size')).loc[order]
  assert np.array_equal(g[['N','Correct unique','Contained','K']],z)
  assert np.allclose(100*z.all_in/g.N,g.Observed)
 assert np.array_equal(types.TP+types['Multiple with reference'],types.Contained)
 assert np.allclose([g.Excess.mean()for g in groups],[51.29,20.51],atol=.005)
 f['Shared inclusion']=f['Contained']-f['Correct unique']
 f['Absent']=f.N-f.Contained
 sums=f.groupby('Method')[['Correct unique','Shared inclusion','Absent']].sum().loc[names]
 assert np.array_equal(sums,[[8350,26650,7481],[1943,40310,228]])
 assert np.array_equal(groups[0].K,groups[1].K)
 sat=groups[1][groups[1]['All K active']==groups[1].N].index.to_list()
 assert sum(groups[1].N.loc[sat])==25022 and len(sat)==4
 assert set(sat)=={'BATCH','IFNB','MARROW','PANCREAS'}
 f.to_csv(src/'SourceData_FigS6_outcomes.csv',index=False)
 canvas(169.5)
 a=frame(3,3,242,144,'a','AUCell')
 b=frame(259,3,242,144,'b','Default scGate')
 c=frame(3,155,242,137,'c','Mean candidate set size')
 d=frame(259,155,242,137,'d','Reference inclusion in 42,481 cells')
 e=frame(3,304,281,171,'e','Baron (human) by reference type')
 ff=frame(296,304,205,171,'f','All types active in scGate')
 for aa,group,color,sym in zip([a,b],groups,colors,['o','s']):
  dot(aa,113,7,'white','o',5,muted,.86)
  t(aa,119,7,'Expected',6.95,ink,'left')
  key(aa,170,7,color,sym,'Observed')
  tag(aa,1,26,'Dataset','left')
  tag(aa,100,26,'Containment (%)')
  tag(aa,163,26,'Exp.')
  tag(aa,191,26,'Obs.')
  tag(aa,222,26,'Excess (pp)',color=ink,size=6.7)
  for tick in [0,25,50,75,100]:
   xx=58+tick*.865
   l(aa,xx,33,xx,130,line,.5)
   t(aa,xx,137,tick,6.35,muted)
  for j,(ds,u) in enumerate(group.iterrows()):
   y=38.5+10.7*j
   if j%2==0:box(aa,0,y-5.25,242,10.5,soft)
   t(aa,2,y,nice(ds),6.75,ink,'left',False)
   xx=58+u.Expected*.865;xe=58+u.Observed*.865
   l(aa,xx,y,xe,y,color,1.9)
   same=abs(xe-xx)<1e-6
   dot(aa,xx,y,'white','o',6.5 if same else 4.55,muted,.77)
   dot(aa,xe,y,color,sym,3.5 if same else 4.9,'white',.38)
   for x,val in zip([163,191],[u.Expected,u.Observed]):t(aa,x,y,f'{val:.1f}',6.7,ink)
   col=np.array(mpl.colors.to_rgb(color));ratio=(u.Excess/70)*.34+.048
   box(aa,208,y-4.96,33,9.92,1-ratio*(1-col))
   t(aa,224,y,f'{u.Excess:.1f}',6.8,ink,'center',True)
 for x,col,name in [(133,blue,'AUCell'),(188,orange,'scGate')]:
  box(c,x,5,7,4,col);t(c,x+10,7,name,6.9,ink,'left')
 tag(c,1,26,'Dataset','left');tag(c,62,26,'K');tag(c,118,26,'Mean size in type units')
 tag(c,181,26,'Mean');tag(c,221,26,'Size / K (%)')
 for j,ds in enumerate(order):
  y=39+j*11.45
  if j%2==0:box(c,0,y-5.6,242,11.2,soft)
  t(c,2,y,nice(ds),6.65,ink,'left')
  kval=int(groups[0].loc[ds,'K']);t(c,62,y,kval,6.7,muted)
  for ii,(gg,col)in enumerate(zip(groups,colors)):
   u=gg.loc[ds]
   y0=y+(-2.3 if ii==0 else 2.3)
   for k in range(kval):
    x=72+6.41*k
    box(c,x,y0-1.85,6,3.7,'#DCE6ED',z=1)
    pct=np.clip(u['Mean size']-k,0,1)
    if pct>0:box(c,x,y0-1.85,6*pct,3.7,col,z=2)
  t(c,178,y,f'{groups[0].loc[ds,"Mean size"]:.1f}',6.5,blue,'right')
  t(c,183,y,f'{groups[1].loc[ds,"Mean size"]:.1f}',6.5,orange_d,'left')
  t(c,219,y,f'{groups[0].loc[ds,"breadth"]:.1f}',6.5,blue,'right')
  t(c,224,y,f'{groups[1].loc[ds,"breadth"]:.1f}',6.5,orange_d,'left',ds in sat)
 outcome=['Unique','Multiple','Absent']
 outcome_cols=['#05736E','#8DBBDD','#C65855']
 from matplotlib.patches import PathPatch
 from matplotlib.path import Path as MPath
 def flow(x1,y1,x2,y2,h,col):
  mid=(x1+x2)/2
  vv=[(x1,y1),(mid,y1),(mid,y2),(x2,y2),(x2,y2+h),(mid,y2+h),(mid,y1+h),(x1,y1+h),(x1,y1)]
  path=MPath(vv,[1,4,4,4,2,4,4,4,79])
  d.add_patch(PathPatch(path,fc=col,ec='none',alpha=.74,zorder=2))
 tag(d,65,26,'AUCell',color=blue);tag(d,177,26,'scGate',color=orange_d);tag(d,121,26,'Reference')
 for i,outcome_label in enumerate(outcome):
  yy=46+i*35.5
  box(d,97,yy-8.5,48,17,tuple(.85+.15*np.array(mpl.colors.to_rgb(outcome_cols[i]))))
  t(d,121,yy,outcome_label,7,ink,'center',True)
 for h,nam in enumerate(names):
  x1,x2,x3=(5,43,67)if h==0 else (237,199,175)
  y1=81.5-16
  for j,(v,color)in enumerate(zip(sums.loc[nam].values,outcome_cols)):
   ht=v/42481*32;yy=46+35.5*j
   flow(x1,y1,x2,yy-ht/2,ht,color)
   box(d,x1-1.9,y1,3.8,ht,color,z=3)
   box(d,x2-1.9,yy-ht/2,3.8,ht,color,z=3)
   t(d,x3,yy-4,f'{int(v):,}',7.6,ink,'center',True)
   t(d,x3,yy+5,f'{100*v/42481:.1f}%',6.8,muted)
   y1+=ht
 for j,(na,col) in enumerate(zip(['Unique','Multiple','Absent'],outcome_cols)):
  xy=[157,195,243][j];box(e,xy,4.5,5,5,col);t(e,xy+8,7,na,6.65,ink,'left')
 def band(ax,x,y,ww,hh,v,reverse=False):
  frac=np.array(v)/sum(v)
  assert min(frac)>=0 and np.isclose(sum(frac),1)
  for value,col in zip(frac,outcome_cols):
   seg=ww*value
   if reverse:x-=seg
   if value>0:box(ax,x,y-hh/2,seg,hh,col,z=2)
   if not reverse:x+=seg
 kx=types[types.Dataset=='Baron']
 left,right=[kx[kx.Method==m].set_index('Category')for m in names]
 assert len(left)==len(right)==14
 tag(e,2,26,'TP','left',blue);tag(e,58,26,'AUCell (%)',color=blue)
 tag(e,139,26,'Type and cells');tag(e,222,26,'scGate (%)',color=orange_d);tag(e,279,26,'TP','right',orange_d)
 aliases={'activated_stellate':'Act. stellate','quiescent_stellate':'Qui. stellate','t_cell':'T cell'}
 for j,k in enumerate(left.sort_values('Support',ascending=False).index):
  y=37.45+9.6*j
  if j%2==0:box(e,0,y-4.75,281,9.5,soft)
  u,v=left.loc[k],right.loc[k]
  assert u.Support==v.Support
  t(e,98,y,aliases.get(k,k.capitalize()),6.6,ink,'left')
  t(e,182,y,f'{int(u.Support):,}',6.45,muted,'right')
  for h,xx in enumerate([u,v]):
   t(e,17 if not h else 264,y,int(xx.TP),6.7,blue if not h else orange_d,'right'if not h else 'left',xx.TP>0)
   band(e,92 if not h else 188,y,69,6.9,[xx.TP,xx.Contained-xx.TP,xx.Support-xx.Contained],not h)
 tag(ff,1,26,'Dataset','left');tag(ff,57,26,'K');tag(ff,90,26,'Cells')
 tag(ff,156,26,'Correct unique calls')
 for j,(x,lab,col)in enumerate([(137,'AUCell',blue),(184,'scGate',orange_d)]):tag(ff,x,36,lab,color=col)
 for j,ds in enumerate([*sat,'Total']):
  y=46+11*j
  if j%2==0:box(ff,0,y-5.25,205,10.5,soft if j!=4 else '#DDEBF2')
  t(ff,2,y,ds,6.75,ink,'left',j==4)
  if j<4:t(ff,57,y,int(groups[0].loc[ds,'K']),6.7,muted)
  sel=[ds] if j!=4 else sat
  for col,gid,x,co in [('N',0,102,ink),('Correct unique',0,147,blue),('Correct unique',1,187,orange_d)]:
   t(ff,x,y,f'{int(groups[gid].loc[sel,col].sum()):,}',6.8,co,'right',j==4)
 l(ff,0,100,205,100,line)
 tag(ff,2,109,'IFNB','left');tag(ff,62,109,'Cells')
 tag(ff,112,109,'AUCell TP (%)',color=blue);tag(ff,175,109,'scGate TP (%)',color=orange_d)
 for ii,k in enumerate(['CD14 Mono','CD16 Mono']):
  y=126+26*ii
  u=types[(types.Dataset=='IFNB')&(types.Category==k)].set_index('Method')
  t(ff,2,y,k,7,ink,'left')
  t(ff,62,y,f'{int(u.loc["AUCell","Support"]):,}',6.9,ink,'center')
  for j,m in enumerate(names):
   v=u.loc[m]
   top=83+63*j
   t(ff,top+28,y-5,f'{int(v.TP):,} ({100*v.TP/v.Support:.1f}%)',6.8,blue if not j else orange_d,'center',True)
   band(ff,top,y+3,56,6.3,[v.TP,v.Contained-v.TP,v.Support-v.Contained])
 save(6)

if __name__=='__main__':
 if len(sys.argv)==1 or '3' in sys.argv:three()
 if len(sys.argv)==1 or '6' in sys.argv:six()