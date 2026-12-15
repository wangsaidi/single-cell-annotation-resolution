"""Figures S7 and S8 from fixed benchmark records. No model inference or network access."""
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
 f=pd.read_csv(src/f'SourceData_FigS{i}.csv')
 records=[g.loc[:,g.notna().any(axis=0)] for _,g in f.groupby('panel',sort=False)]
 assert sum(map(len,records))==len(f)
 return records

def scores8():
 a,d=blocks(8)
 a=a.sort_values('id');ds=datasets[1:]
 counts=pd.read_csv(src/'SourceData_FigS8_counts.csv')
 check=pd.read_csv(src/'SourceData_FigS8_summary.csv')
 assert len(counts)==280 and len(check)==18
 def coef(row):
  m,n,x,y,z=row
  o=math.comb(int(n),2);return (2*(o*z-x*y))/(o*(x+y)-2*x*y)
 maps={};rec=[]
 pairsets=[[frozenset(s.split(' + ')) for s in item.split(' | ')] for item in a.Pairing]
 assert len(set(map(frozenset,pairsets)))==len(pairsets)==105
 for report in ['Individual','Vote']:
  for _,row in counts[counts.Report==report].iterrows():
   key1=frozenset([row['Workflow 1'],row['Workflow 2']])
   maps[row.Cohort,key1]=coef((report,*[int(x)for x in row.iloc[4:8]]))
  if report=='Individual':
   assert all(abs(maps[q,frozenset([k,h])]-v)<1e-9 for q,k,h,v in zip(d.Dataset,d['First workflow'],d['Second workflow'],d['Pairwise ARI']))
  z=np.array([[np.mean([maps[k,e] for e in p]) for k in ds]for p in pairsets])
  avg=z.mean(1);loo=(z.sum(1)[:,None]-z)/7
  assert z.shape==(105,8) and np.isfinite(z).all()
  if report=='Individual':
   assert np.allclose(a[ds],z,atol=1e-10,rtol=0)
   assert np.allclose(a[['Omit '+k for k in ds]],loo,atol=1e-10,rtol=0)
  for k,ar in zip(['All datasets',*ds],[avg,*z.T]):
   test=check[(check.Cohort==k)&(check.Report==report)].iloc[0]
   assert (ar>ar[0]).sum()+1==test.Rank
   np.testing.assert_allclose([ar[0],max(ar[1:]),ar[0]-max(ar[1:])],test[['Mean ARI','Best other mean ARI','Margin']].astype(float),atol=1e-10,rtol=0)
  rec.append((avg,z[0]-z[1:].max(0),loo[0]-loo[1:].max(0),dict(maps)))
  frame8=pd.DataFrame(z,columns=ds);frame8.insert(0,'Pairing',list(a.Pairing));frame8['All']=avg
  for i,e in enumerate(ds):frame8['Omit '+e]=loo[:,i]
  frame8.to_csv(src/f'SourceData_FigS8_{report}.csv',index=False)
  print(report,avg.argsort()[-3:][::-1],avg[0],avg[1:].max(),rec[-1][1],rec[-1][2])
 return a,rec

def seven():
 x,r,p,z=blocks(7)
 assert len(x)==88 and x.n_cells.sum()==42481
 M=np.zeros((10,11),int)
 for g,h,k in zip(x.aic_marker_genes,x.gpt_marker_genes,x.shared_top10):
  u=g.split('|');v=h.split('|')
  assert len(set(u))==len(set(v))==10 and len(set(u)&set(v))==k
  for j,m in enumerate(u):M[j,v.index(m) if m in v else 10]+=1
 assert np.array_equal(M,r[[str(k)for k in range(1,11)]+['Absent']])
 p=p.set_index('Dataset')
 for ds,g in x.groupby('Dataset'):
  cnt=np.zeros(4,int)
  for u,v in itertools.combinations(g.itertuples(),2):cnt[int(u.AICellType==v.AICellType)+2*int(u.GPTCelltype==v.GPTCelltype)]+=1
  assert (p.loc[ds,['Neither','AICellType only','GPTCelltype only','Both']]==cnt).all()
 assert len(z)==28 and np.allclose(z.loss_pct,100*z['Lost matches']/z['Sum of cluster maxima'])
 assert (z['Sum of cluster maxima']-z['Max after merging']==z['Lost matches']).all()
 assert int(x.ordered_markers_equal.sum())==31 and int(x.marker_sets_equal.sum())==54
 canvas(153)
 a=frame(3,3,242,207,'a','Top-ten markers in 88 clusters')
 b=frame(259,3,242,207,'b','Correspondence of marker ranks')
 c=frame(3,221,242,207,'c','Cluster pairs with a shared name')
 d=frame(259,221,242,207,'d','Loss of attainable matches after pooling')
 key(a,5,29,orange,'D','Same order (31)')
 key(a,98,29,teal,'s','Same set, new order (23)')
 box(a,1.4,38.4,7.2,7.2,'#CFDFEB');t(a,5,42,'n',6.3)
 t(a,15,42,'Shared genes when the sets differ (34)',6.9,ink,'left')
 t(a,1,59,'Dataset',7,muted,'left',True);t(a,143,59,'One symbol per cluster',7,muted,'center',True);t(a,233,59,'Total',7,muted,'center',True)
 for j,k in enumerate(datasets):
  g=x[x.Dataset==k].sort_values(['ordered_markers_equal','shared_top10'],ascending=False)
  y=75+14.9*j
  if j%2==0:box(a,1,y-7.45,240,14.9,soft)
  t(a,3,y,nice(k),7,ink,'left');t(a,233,y,len(g),7,ink,'center',True)
  for i,u in enumerate(g.itertuples()):
   X=62+i*9.02
   if u.ordered_markers_equal:dot(a,X,y,orange,'D',5.85,'none',0)
   elif u.marker_sets_equal:dot(a,X,y,teal,'s',7.4,'none',0)
   else:
    box(a,X-3.85,y-4.4,7.7,8.8,'#CFDFEB')
    t(a,X,y+.1,int(u.shared_top10),6.5,ink)
 cm=LinearSegmentedColormap.from_list('shared',['#F0F6FA','#8FCAD2','#27849A','#114A70'])
 t(b,1,29,'Clusters (%)',7,muted,'left')
 for step in range(100):box(b,49+step*.88,26,.91,6,cm(step/99))
 for val in [0,20,40,65]:t(b,49+val/65*88,39,val,6.4,muted)
 t(b,101,50,'GPTCelltype rank',7,ink,'center',True)
 t(b,9,133,'AICellType rank',7,ink,'center',True,rotation=90)
 t(b,204,50,'Absent (%)',7,ink,'center',True)
 for i in range(10):
  X=42+13.25*i;Y=72.4+13.25*i
  t(b,27,Y,i+1,6.8,muted);t(b,X,60,i+1,6.8,muted)
  for j in range(10):
   vv=M[i,j]*100/88
   xx=42+13.25*j
   box(b,xx-6.35,Y-6.35,12.7,12.7,cm(vv/65))
   if i==j:t(b,xx,Y,round(vv),6.6,'white','center',True)
  v=100*M[i,10]/88
  box(b,178,Y-3.9,43,7.8,soft)
  box(b,178,Y-3.9,43*v/35,7.8,orange)
  t(b,238,Y,f'{v:.1f}',6.8,ink,'right')
 l(b,172,65.8,172,198,line)
 for val in (0,35):t(b,178+43*val/35,60,val,6.4,muted)
 ds4=['Baron','Baron_mouse','BATCH','IFNB']
 assert p.Both.sum()==13 and p['AICellType only'].sum()==3 and p['GPTCelltype only'].sum()==19
 key(c,5,29,blue,'o','AICellType only')
 key(c,90,29,violet,'D','Both')
 key(c,137,29,orange,'s','GPTCelltype only')
 t(c,2,49,'Dataset',7,muted,'left',True);t(c,119,49,'Pairs sharing a name',7,muted,'center',True);t(c,236,49,'Shared / all',7,muted,'right',True)
 for j,ds in enumerate(ds4):
  y=70+34*j
  if j%2==0:box(c,1,y-15.3,240,30.6,soft);box(d,1,y-15.3,240,30.6,soft)
  t(c,2,y,nice(ds),7,ink,'left')
  s=p.loc[ds]; idx=0
  for col,color,m in [('AICellType only',blue,'o'),('Both',violet,'D'),('GPTCelltype only',orange,'s')]:
   for k in range(int(s[col])):
    dot(c,63+idx*8.8,y,color,m,5.7 if m=='D' else 6.6,'none',0);idx+=1
  t(c,232,y,f'{idx} / {idx+int(s.Neither)}',7.1,ink,'right',True)
 l(c,1,189,241,189)
 t(c,2,199,'All nine datasets',7.2,ink,'left',True)
 for pos,v,col,mark in [(91,3,blue,'o'),(128,13,violet,'D'),(167,19,orange,'s')]:
  dot(c,pos-9,199,col,mark,5.5);t(c,pos,199,v,7.5,ink,'center',True)
 t(c,232,199,'35 / 501',7.3,ink,'right',True)
 key(d,6,29,blue,'o','AICellType')
 key(d,85,29,orange,'s','GPTCelltype')
 t(d,75,49,'Loss per repeated name (%)',7,muted,'center',True)
 t(d,171,49,'Affected',7,muted,'center',True);t(d,239,49,'Lost matches',7,muted,'right',True)
 for v in [0,10,20,30,40]:
  X=7+3.39*v
  l(d,X,55,X,187,'#C1D4DF',.5)
  t(d,X,195,v,6.7,muted)
 for j,ds in enumerate(ds4):
  for h,(who,col,m) in enumerate([('AICellType',blue,'o'),('GPTCelltype',orange,'s')]):
   g=z[(z.Dataset==ds)&(z.Method==who)]
   y=70+j*34-6.7+13.4*h
   l(d,25 if (g.loss_pct==0).sum()>1 else 7,y,149,y,'#D5E1E8',.48)
   for val,num in g.loss_pct.value_counts().items():
    shift=(-2.55 if val<15.8 else 2.55) if ds=='BATCH' and h==1 and 15<val<16 else 0.
    dot(d,7+val*3.39,y+shift,col,m,5.25)
    if num>1:t(d,14,y,'×'+str(num),6.4,col,'left',True)
   t(d,174,y,f'{sum(g.loss_pct>0)} / {len(g)}',7,ink)
   t(d,235,y,f'{int(g["Lost matches"].sum()):,}',7.2,blue if not h else orange_d,'right',True)
 l(d,151,55,151,187,line,.6)
 save(7)

def eight():
 a,items=scores8()
 canvas(157)
 a1=frame(3,3,498,125,'a','Rank of the within-group pairing under two CellTypist reports')
 b=frame(3,140,242,179,'b','Margin in each dataset')
 c=frame(259,140,242,179,'c','Margin after omitting each dataset')
 d=frame(3,330,498,109,'d','Three leading pairings with individual calls')
 methods=['Individual','Vote'];colors=[blue,orange_d];marks=['o','s']
 key(a1,320,7,blue,'o','Individual calls')
 key(a1,406,7,orange_d,'s','Cluster votes')
 X=lambda i:32+i*227/104
 Y=lambda k:99-(k-.4)*72/.30
 t(a1,5,62,'Mean ARI',7,ink,rotation=90)
 for yy in [.4,.5,.6,.7]:
  l(a1,31,Y(yy),260,Y(yy),line,.5)
  t(a1,25,Y(yy),f'{yy:.1f}',6.6,muted,'right')
 for tick in [1,25,50,75,105]:t(a1,X(tick-1),107,tick,6.7,muted)
 t(a1,146,119,'Rank among 105 pairings',7)
 l(a1,271,24,271,120,line,.7)
 for i,(avg,_,_,_) in enumerate(items):
  rank=(-avg).argsort()
  color=colors[i];mark=marks[i]
  assert np.array_equal(rank[:3],[0,15,30] if i==0 else [15,0,30])
  a1.plot(X(np.arange(105)),Y(avg[rank]),marker=mark,ms=2.2,mec='none',ls='none',c=color,zorder=3)
  n=rank.tolist().index(0)
  dot(a1,X(n),Y(avg[0]),color,'D',5.7)
  yy=(31,42)[i];xx=(67,85)[i]
  l(a1,X(n)+4.7,Y(avg[0]),xx-3,yy,color,.65)
  t(a1,xx,yy,'1st' if not i else '2nd',7.5,color,'left',True)
 t(a1,283,30,'CellTypist report',7,muted,'left',True)
 t(a1,408,30,'Individual',7.4,blue,'center',True)
 t(a1,470,30,'Vote',7.4,orange_d,'center',True)
 for j,name in enumerate(['Within-group ARI','Best alternative ARI','Margin','Within-group rank']):
  y=48+18.7*j
  if j%2==0:box(a1,281,y-9,215,18,soft)
  t(a1,285,y,name,7.2,ink,'left',j in (2,3))
  for i,(av,*_)in enumerate(items):
   dif=av[0]-av[1:].max()
   s=[f'{av[0]:.4f}',f'{av[1:].max():.4f}',f'{dif:+.4f}'.replace('-','−'),str(1+sum(av>av[0]))+' / 105'][j]
   t(a1,[408,470][i],y,s,7.7,colors[i] if j>1 else ink,'center',j>1)
 ds=datasets[1:]
 for i,ax in enumerate([b,c]):
  def scale(x):return (59+(x+.04)*108/.08) if not i else (59+(x+.010)*108/.03)
  ticks=[-.04,-.02,0,.02,.04] if not i else [-.01,0,.01,.02]
  lx=scale(0)
  t(ax,1,29,'Dataset' if not i else 'Omitted',7,muted,'left',True)
  t(ax,113,29,'Mean ARI difference',7,muted,'center',True)
  t(ax,191,29,'Individual',6.8,blue,'center',True);t(ax,227,29,'Vote',6.8,orange_d,'center',True)
  for val in ticks:
   l(ax,scale(val),37,scale(val),161,muted if val==0 else line,.74 if val==0 else .45)
   t(ax,scale(val),170,'0' if val==0 else f'{val:.2f}'.replace('-','−'),6.6,muted)
  for j,k in enumerate(ds):
   y=45+15.4*j
   if j%2==0:box(ax,0,y-7.7,242,15.4,soft)
   t(ax,2,y,nice(k),6.8,ink,'left')
   vals=[item[i+1][j]for item in items]
   l(ax,scale(vals[0]),y-1.9,scale(vals[1]),y+1.9,'#97AFC2',.86)
   for h,val in enumerate(vals):
    dot(ax,scale(val),y-1.9+3.8*h,colors[h],marks[h],5)
    show=f'{val:+.4f}'.replace('-','−') if abs(val)>.00005 else f'{val:+.7f}'
    t(ax,191+36*h,y,show,6.75 if len(show)<9 else 6.12,colors[h])
 av=items[0][0];maps=items[0][-1]
 t(d,496,7,'Mean pairwise ARI',7,muted,'right')
 palette=dict(zip(['ACTINN','CellTypist','scANVI','scSorter','AUCell','scGate','AICellType','GPTCelltype'],[blue,blue,'#963367','#963367',teal,teal,'#AC461A','#AC461A']))
 for j,i in enumerate(av.argsort()[-3:][::-1]):
  x=170*j
  pairs=[s.split(' + ') for s in a.Pairing.iloc[i].split(' | ')]
  box(d,x+1,22,156,16,'#DBEEF5' if j==0 else soft)
  t(d,x+6,30,'Rank '+str(j+1),7.4,ink,'left',True)
  t(d,x+151,30,f'{av[i]:.4f}',7.5,ink,'right',True)
  for e,(u,v) in enumerate(pairs):
   y=50+17*e
   ar=np.mean([maps[k,frozenset([u,v])] for k in ds])
   t(d,x+51,y,u,7,ink,'right',True if e<2 else False)
   t(d,x+107,y,v,7,ink,'left',True if e<2 else False)
   l(d,x+56,y,x+67,y,'#ADBDCB',.75);l(d,x+91,y,x+102,y,'#ADBDCB',.75)
   dot(d,x+56,y,palette[u],'o',5.2)
   dot(d,x+102,y,palette[v],'o',5.2)
   t(d,x+79,y,f'{ar:.3f}',7,ink)
  if j<2:l(d,x+164,22,x+164,107,line,.5)
 save(8)

if __name__=='__main__':
 if len(sys.argv)==1 or '7' in sys.argv:seven()
 if len(sys.argv)==1 or '8' in sys.argv:eight()
