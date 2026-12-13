"""Vector supplementary figures from audited tables. Run analyse.py and rank_check.py first."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap, to_rgb
import numpy as np
import pandas as pd
from PIL import Image
import pymupdf as pdf
from analyse import ROOT, OUT, DS

mpl.rcParams.update({'font.family':['Arial','DejaVu Sans'],'font.size':6.2,'pdf.fonttype':42,
    'svg.fonttype':'none','svg.hashsalt':'scGate-sensitivity','savefig.facecolor':'white',
    'figure.facecolor':'white','axes.unicode_minus':True})
INK='#142F3D'; TEXT='#43606B'; RULE='#C5D5DC'; PALE='#F0F5F6'
FIX='#006A61'; ADAPT='#743F8B'; GOLD='#BA511E'; UNIQUE='#007970'; WRONG='#D99233'
MULTI='#526C9B'; NONE='#DBE3E9'; DEEP='#204D73'; BLACK='#102C3A'
def load(f):return pd.read_csv(OUT/(f+'.csv'),keep_default_na=False,na_values=[''])
def tone(col,q):return 1-(1-np.array(to_rgb(col)))*q
def span(a,b):return str(int(a)) if a==b else f'{int(a)}–{int(b)}'
class Canvas:
    W=520
    def __init__(self,h):
        self.H=h
        self.fig=plt.figure(figsize=(183/25.4,183/25.4*h/self.W),dpi=160)
        self.ax=self.fig.add_axes([0,0,1,1],xlim=(0,self.W),ylim=(h,0))
        self.ax.axis('off')
    def t(self,x,y,s,fs=6.1,c=INK,ha='left',bold=False,**kw):
        return self.ax.text(x,y,str(s),va='center',ha=ha,color=c,fontsize=fs,
                         weight='bold' if bold else 'normal',zorder=10,**kw)
    def box(self,x,y,w,h,c,z=2,edge='none',lw=.5):
        self.ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor=edge,lw=lw,zorder=z))
    def line(self,x,y,u,v,c=RULE,lw=.5,z=3,ls='-'):
        self.ax.plot([x,u],[y,v],color=c,lw=lw,zorder=z,ls=ls,solid_capstyle='butt')
    def dot(self,x,y,col,m='o',size=3.3,edge='white',ew=.45,z=6):
        self.ax.plot(x,y,marker=m,ms=size,mfc=col,mec=edge,mew=ew,zorder=z,ls='none')
    def title(self,x,y,letter,title):
        self.t(x,y-.5,letter,9.2,INK,bold=True)
        self.t(x+12,y,title,7.25,INK,bold=True)
    def key(self,x,y,c,label):
        self.box(x,y-2,4,4,c);self.t(x+6,y,label,5.9,TEXT)
    def stack(self,x,y,w,h,vals,colors):
        assert abs(sum(vals)-1)<1e-8
        for v,c in zip(vals,colors):
            if v:self.box(x,y,w*v,h,c)
            x+=w*v
    def export(self,name):
        self.fig.canvas.draw()
        renderer=self.fig.canvas.get_renderer()
        for obj in self.ax.texts:
            bb=obj.get_window_extent(renderer)
            assert self.fig.bbox.contains(bb.x0,bb.y0) and self.fig.bbox.contains(bb.x1,bb.y1),obj.get_text()
        for ext in ['pdf','svg']:
            self.fig.savefig(ROOT/(name+'.'+ext),transparent=False)
        plt.close(self.fig)
        with pdf.open(ROOT/(name+'.pdf')) as doc:
            page=doc[0]
            assert not page.get_images() and abs(page.rect.width*25.4/72-183)<.05
            for dpi in (216,600):
                p=page.get_pixmap(dpi=dpi,alpha=False)
                im=Image.frombytes('RGB',(p.width,p.height),p.samples)
                if dpi==600:
                    im.save(ROOT/(name+'.tif'),dpi=(dpi,dpi),compression='tiff_lzw')
                else:im.save(ROOT/(name+'.png'),dpi=(dpi,dpi))
        print(name,round(self.H/self.W*183,2),'mm high')

def native():
    g=load('training_grid_verified'); means=load('training_means')
    scores=load('heldout_scores')
    chosen=load('selected_summary').query('cohort=="Fig6"').set_index('dataset')
    m=load('IFNB_monocytes').query('cohort=="Fig6" and arm=="selected"').set_index('cell_type')
    q=Canvas(447)
    q.title(4,8,'a','scGate sensitivity in training folds')
    for x,col,mk,label in [(190,FIX,'o','maxRank 1500'),(258,ADAPT,'s','Adaptive maxRank')]:
        q.line(x,8,x+11,8,col,1.15);q.dot(x+5.5,8,col,mk,3.3);q.t(x+15,8,label,6,TEXT)
    q.line(349,4.5,349,11.5,GOLD,.85,ls='--');q.t(354,8,'Default threshold',6,TEXT)
    q.dot(431,8,'white','D',5,INK,1);q.t(437,8,'Selected in 5/5 folds',6,TEXT)
    q.line(4,15,516,15)
    q.t(6.4,63,'Training macro-F1',6.4,INK,'center',True,rotation=90)
    q.title(4,124,'b','Training calls across thresholds')
    q.key(190,124,UNIQUE,'Unique');q.key(233,124,MULTI,'Multiple');q.key(280,124,NONE,'Unassigned')
    q.t(516,124,'Five-fold mean   ·   Each bar totals 100%',6,TEXT,'right')
    q.line(4,131,516,131)
    for j,ds in enumerate(DS):
        x=28+123*j; w=115; y=30;h=62; xx=x+6.5+np.arange(9)*12.75
        a=means[means.dataset==ds]
        ad=a[a.rule=='adaptive'].iloc[0]
        q.t(x+1,22.3,ds,7,INK,bold=True)
        q.t(x+w-1,22.3,'Adaptive '+span(ad.rank_min,ad.rank_max),5.9,ADAPT,'right',True)
        if j:
            q.line(x-4,18,x-4,105,RULE,.4); q.line(x-4,135,x-4,198,RULE,.4)
        for v in [0,.25,.5,.75,1]:
            yy=y+h*(1-v)
            if not j:q.t(x-2.4,yy,('%.2f'%v).rstrip('0').rstrip('.'),5.6,TEXT,'right')
            q.line(x,yy,x+w,yy,RULE if v in (0,1) else '#E4ECEE',.42)
        q.line(xx[1],y,xx[1],y+h+1,GOLD,.8,z=4,ls=(0,(2,1.8)))
        for k,(kind,col,mk) in enumerate([('fixed',FIX,'o'),('adaptive',ADAPT,'s')]):
            z=a[a.rule==kind].sort_values('pos_thr')
            f=g[(g.dataset==ds)&(g.rule==kind)]
            for _,r in f.groupby('fold'):
                q.ax.plot(xx,y+h*(1-r.sort_values('pos_thr').macro_f1.to_numpy()),lw=.48,color=tone(col,.40),zorder=4)
            vals=z.macro_f1.to_numpy()
            q.ax.plot(xx,y+h*(1-vals),lw=1.06,color=col,zorder=5,ls='-' if k==0 else (0,(3,1)))
            for i,t in enumerate(z.itertuples()):
                cy=y+h*(1-t.macro_f1)
                q.dot(xx[i],cy,col,mk,3.5 if k==0 else 3.1)
                if t.selected_folds==5:q.dot(xx[i],cy,'none','D',7.3,INK,.95,8)
                top=135+k*27
                if not j and i==0:
                    q.t(25.5,top+11,'1500' if k==0 else 'Adapt.',5.8,col,'right',True)
                base=top+22
                for v,fc in [(t.unique,UNIQUE),(t.multi,MULTI),(t.unassigned,NONE)]:
                    q.box(xx[i]-5.1,base-22*v,10.2,22*v,fc)
                    base-=22*v
                if t.selected_folds==5:
                    q.box(xx[i]-5.9,top-.8,11.8,23.6,'none',4,INK,.85)
        for i,u in enumerate(xx):
            for ty in [99,190]:
                q.t(u,ty,f'{(i+1)/10:.1f}',5.6,GOLD if i==1 else TEXT,'center',i==1)
    q.t(272,109,'Positive threshold',6.3,INK,'center',True)
    q.t(272,199.8,'Positive threshold',6.3,INK,'center',True)
    q.line(4,115,516,115,RULE,.65)
    q.line(4,207,516,207,RULE,.65)
    q.title(4,216,'c','Held-out calls on Figure 6 cells')
    q.t(305,216,'5,006 matched cells',6,TEXT,'right')
    q.title(315,216,'d','Candidate-set ARI bounds')
    q.t(516,216,'Default ARI = 0',6,TEXT,'right')
    q.key(4,228,UNIQUE,'Correct unique');q.key(68,228,WRONG,'Wrong unique')
    q.key(130,228,MULTI,'Multiple');q.key(174,228,NONE,'Unassigned')
    q.t(315,228,'Bounds reflect unknown membership of multiple calls',5.9,TEXT)
    for x,label,align in [(4,'Dataset','left'),(55,'Cells','right'),(76,'maxRank','center'),(103,'Cutoff','center'),(179,'All cells (%)','center'),(255,'Unique','center'),(290,'Macro-F1','center')]:
        q.t(x,241,label,5.9,TEXT,align,True)
    q.t(369,241,'Adjusted Rand index',5.9,TEXT,'center',True)
    q.t(474,241,'Lower    –    Upper',5.9,TEXT,'center',True)
    q.line(4,247,516,247);q.line(310,211,310,322)
    def axpos(v):return 323+100*v/.8
    for i,ds in enumerate(DS):
        s=chosen.loc[ds]; y=256+15.8*i
        if i%2==0:q.box(4,y-7.5,512,15,PALE,z=0)
        col=FIX if s.rank_min==1500 else ADAPT
        q.t(4,y,ds,6.1,INK,bold=True); q.t(55,y,f'{s.n:,}',5.95,TEXT,'right')
        q.t(76,y,span(s.rank_min,s.rank_max),6.1,col,'center',True)
        q.t(103,y,f'{s.threshold:.1f}',6.3,INK,'center',True)
        q.stack(120,y-4.5,118,9,np.array([s.correct,s.wrong,s.multi,s.unassigned])/s.n,[UNIQUE,WRONG,MULTI,NONE])
        q.t(255,y,f'{s.unique_coverage:.1%}',6.25,INK,'center',True)
        q.t(290,y,f'{s.macro_f1:.3f}',6.25,INK,'center',True)
        u=axpos(s.ari_lower);v=axpos(s.ari_upper)
        q.line(323,y,u,y,'#ACBFC6',.85);q.dot(323,y,'white','o',4.2,TEXT,.8)
        q.line(u,y,v,y,col,2.3)
        for t in (u,v):q.line(t,y-3.8,t,y+3.8,col,1.22)
        q.t(474,y,f'{s.lower_display:.4f}  –  {s.upper_display:.4f}',6.4,col,'center',True)
    def ticks(x,w,y,t,lab):
        q.line(x,y,x+w,y,TEXT,.45)
        for p,j in zip(t,lab):
            q.line(x+w*p,y,x+w*p,y+2,TEXT,.5);q.t(x+w*p,y+6.6,j,5.6,TEXT,'center')
    ticks(120,118,312,np.arange(5)/4,[0,25,50,75,100])
    ticks(323,100,312,np.arange(5)/4,['0','0.2','0.4','0.6','0.8'])
    q.line(4,327,516,327,RULE,.65);q.line(231,332,231,442)
    q.title(4,336,'e','BATCH  ·  Single-parameter changes')
    q.t(5,348,'Held-out cells with a unique call',6,TEXT)
    q.t(225,348,'n = 1,256',6,TEXT,'right')
    batch=scores.query('dataset=="BATCH" and fold=="pooled" and cohort=="Fig6"').set_index('arm')
    for x,label in [(4,'Setting'),(60,'maxRank'),(86,'Cutoff'),(144,'Unique (%)'),(210,'Cells')]:
        q.t(x,360,label,5.8,TEXT,'left' if x==4 else 'center',True)
    q.line(4,366,225,366)
    for i,(arm,label,col) in enumerate([('default','Default',TEXT),('rank_only','Rank only',ADAPT),('selected','Threshold only',FIX)]):
        y=376+19*i; b=batch.loc[arm];r=b.unique_coverage
        q.t(4,y,label,5.8,INK,bold=True);q.t(60,y,span(b.rank_min,b.rank_max),5.9,col,'center',True)
        q.t(86,y,f'{b.threshold:.1f}',6.1,INK,'center')
        q.line(104,y,186,y,RULE,1)
        q.line(104,y,104+82*r,y,col,2)
        q.dot(104+82*r,y,col,'o',5.2)
        q.t(104+82*r+5,y,f'{100*r:.1f}',5.85,col,bold=True,bbox=dict(fc='white',ec='none',pad=.6))
        q.t(210,y,int(b['unique']),6.4,col,'center',True)
    ticks(104,82,426,np.arange(5)/4,[0,25,50,75,100])
    q.title(238,336,'f','IFNB  ·  Separating and naming monocytes')
    q.t(516,336,'1500  /  0.8',6,FIX,'right',True)
    q.t(238,348,'Reference',6,TEXT,bold=True);q.t(294,348,'Cells',6,TEXT,'center',True)
    q.t(409,348,'scGate output (cells)',6,TEXT,'center',True)
    cols=['CD14 Mono','CD16 Mono','DC','unassigned']
    for i,k in enumerate(cols):
        q.t(333+51*i,359,'Unassigned' if i==3 else k,6.1,TEXT,'center',True)
    for i,k in enumerate(cols[:2]):
        b=m.loc[k];y=372+i*15
        q.t(238,y,k,6,INK,bold=True);q.t(294,y,int(b.n),6.1,TEXT,'center')
        for j,label in enumerate(cols):
            v=int(b[label]);frac=v/b.n
            col=UNIQUE if i==j else (DEEP if j==3 else GOLD)
            q.box(309+51*j,y-6.7,49,13.4,PALE if not v else tone(col,.18+.82*frac))
            if i==j:q.box(309+51*j,y-6.7,49,13.4,'none',4,UNIQUE,.8)
            q.t(333+51*j,y,v,6.65,'white' if frac>.56 else (INK if v else TEXT),'center',True)
    q.t(238,402,'CD14 Mono × CD16 Mono',6,INK,bold=True)
    q.t(516,402,f'{int(b.cross_pairs):,} pairs',6,TEXT,'right')
    for i,(label,v,col) in enumerate([('Different outputs',b.separated,DEEP),('Different unique labels',b.separated_both_unique,ADAPT),('Both correctly named',b.both_correct,FIX)]):
        y=413+i*12.5
        q.t(238,y,label,6,INK)
        q.box(304,y-2.8,121,5.6,PALE)
        q.box(304,y-2.8,121*v/b.cross_pairs,5.6,col)
        q.t(468,y,f'{int(v):,}',6.1,INK,'right')
        q.t(515,y,f'{v/b.cross_pairs:.2%}',6.2,col,'right',True)
    q.export('scGate_native')
if __name__=='__main__':
    native()
