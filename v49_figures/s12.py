"""Render Supplementary Figures S1 and S2 using only the archived source-data CSVs.

Run this module via render_v49.py.
The trained gate settings used for highlights come from S1, never S2. Intervals
in S1d are identification bounds for incomplete outputs. No model is retrained.
"""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from PIL import Image
import os
P = Path(os.environ['V49_PLOT_DIR'])
S=P/'source_data'; FIG=P/'figures'; QA=P/'qa'
FIG.mkdir(exist_ok=True); QA.mkdir(exist_ok=True)
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'scGate_S12',
'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
'font.size':7,'figure.facecolor':'white','savefig.facecolor':'white','savefig.transparent':False})
INK='#15344D'; MID='#435E74'; GR='#D7E3EB'; LT='#F3F7F9'
TEAL='#007E7E'; PUR='#794BA2'; ORANGE='#C95A1C'; BLUE='#3976A8'
UNIQUE=TEAL; MULTI='#7699C0'; WRONG='#E7A146'; NONE='#DCE6ED'; BLACK='#101820'
DS=['BATCH','IFNB','MARROW','PANCREAS']
W=178*72/25.4
def read(k):
    n=2 if k.startswith('rank_') else 1
    with ZipFile(S/f'SourceData_FigS{n}.zip') as z:
        return pd.read_csv(z.open(k+'.csv'),keep_default_na=False,na_values=[''])
def sel():
    df=read('selected_summary').query('cohort=="Fig6"').set_index('dataset').loc[DS]
    assert df.n.sum()==5006
    return df
def span(a,b):return f'{a:,.0f}' if a==b else f'{a:.0f}–{b:.0f}'
def tint(col,p):return 1-(1-np.array(to_rgb(col)))*p
def contrast(c):
    v=np.array(to_rgb(c))
    v=np.where(v>.04045,((v+.055)/1.055)**2.4,v/12.92)
    return 'white' if np.dot([.2126,.7152,.0722],v)<.236 else '#0D273A'
class Page:
    def __init__(self,h):
        self.h=h
        self.f=plt.figure(figsize=(178/25.4,h/72))
        self.bg=self.f.add_axes([0,0,1,1],xlim=(0,W),ylim=(h,0))
        self.bg.axis('off')
        self.axes={};self.rows=[]
    def text(self,x,y,s,fs=7,c=INK,ha='left',b=False,**kw):
        return self.bg.text(x,y,str(s),fontsize=fs,color=c,ha=ha,va='center',weight='bold' if b else 'normal',zorder=10,**kw)
    def head(self,x,y,l,s):
        self.text(x,y-.6,l,11,INK,b=True)
        self.text(x+13,y,s,8.5,INK,b=True)
    def line(self,x,y,u,v,c=GR,lw=.62,ls='-'):
        self.bg.plot([x,u],[y,v],ls=ls,c=c,lw=lw,zorder=4,solid_capstyle='butt')
    def dot(self,x,y,c,marker='o',s=4,edge='white',lw=.52):
        self.bg.plot(x,y,marker=marker,ms=s,mfc=c,mec=edge,mew=lw,zorder=8,ls='none')
    def box(self,x,y,w,h,c,edge='none',lw=.5):
        self.bg.add_patch(Rectangle((x,y),w,h,fc=c,ec=edge,lw=lw,zorder=2))
    def key(self,x,y,c,s,edge='none'):
        self.box(x,y-2.65,5.3,5.3,c,edge,1.15);self.text(x+8,y,s,6.55,MID)
    def curve(self,x,y,c,m,s,ls='-'):
        self.line(x,y,x+12,y,c,1.35,ls)
        self.dot(x+6,y,c,m,4.7); self.text(x+16,y,s,6.55,MID)
    def row(self,l,y,h,left=31,right=501,gap=10):
        w=(right-left-3*gap)/4
        group=[]
        for i,ds in enumerate(DS):
            x=left+i*(w+gap)
            a=self.f.add_axes([x/W,(self.h-y-h)/self.h,w/W,h/self.h])
            a.axis('off')
            self.axes[l+str(i+1)]=a;group.append(l+str(i+1))
        self.rows.append(group)
        return [self.axes[k] for k in group]
    def export(self,n):
        self.f.canvas.draw()
        for group in self.rows:
            bb=np.array([self.axes[k].get_position().bounds for k in group])
            assert np.max(np.ptp(bb[:,1:],axis=0))<1e-5 and np.ptp(np.diff(bb[:,0]))<1e-5

        self.f.savefig(FIG/f'Figure_S{n}.pdf',facecolor='white',transparent=False)
        self.f.savefig(FIG/f'Figure_S{n}.svg',facecolor='white',transparent=False)
        buf=BytesIO()
        self.f.savefig(buf,format='png',dpi=600,facecolor='white',transparent=False)
        buf.seek(0)
        with Image.open(buf) as im:
            im.convert('RGB').save(FIG/f'Figure_S{n}.png',dpi=(600,600))
        plt.close(self.f)
def axis_text(a,x,y,t,sz=6.5,col=MID,ha='center',bold=False,**kw):
    return a.text(x,y,str(t),va='center',ha=ha,fontsize=sz,color=col,
                  weight='bold' if bold else 'normal',clip_on=False,zorder=10,**kw)
def graticule(a,i,labels):
    for t,s in zip([0,.25,.5,.75,1],labels):
        a.axhline(t,c='#BFD1DD' if t in (0,1) else '#E3EBF1',lw=.48,zorder=0)
        if not i:axis_text(a,-.027,t,s,6.4,MID,'right',transform=a.get_yaxis_transform())
def ticks(q,x,w,y,labels):
    q.line(x,y,x+w,y,'#829BAD',.5)
    for j,s in enumerate(labels):
        x1=x+j*w/(len(labels)-1)
        q.line(x1,y,x1,y+2,'#829BAD',.5)
        q.text(x1,y+7,s,6.3,MID,'center')

def native():
    g=read('training_grid_verified');means=read('training_means');scores=read('heldout_scores')
    chosen=sel()
    mono=read('IFNB_monocytes').query('cohort=="Fig6" and arm=="selected"').set_index('cell_type')
    q=Page(458)
    q.head(2,8,'a','scGate training response')
    q.curve(141,8,TEAL,'o','maxRank 1,500')
    q.curve(215,8,PUR,'s','Adaptive maxRank',(0,(2.5,1)))
    q.line(300,4,300,12,ORANGE,1,(0,(2,1.3)));q.text(306,8,'Default threshold',6.55,MID)
    q.dot(394,8,'white','D',6,BLACK,.95);q.text(402,8,'Selected in all five folds',6.55,MID)
    q.line(2,16,502,16)
    q.text(6,66,'Training macro-F1',7,INK,'center',True,rotation=90,rotation_mode="anchor")
    q.head(2,124,'b','Training calls by threshold')
    q.key(168,124,UNIQUE,'One gate'); q.key(218,124,MULTI,'Multiple');q.key(265,124,NONE,'Unassigned')
    q.text(502,124,'Mean across folds  ·  100% per bar',6.45,MID,'right')
    q.line(2,132,502,132)
    arow=q.row('a',35,61,left=33)
    brow=q.row('b',139,48,left=33)
    q.text(28,150,'1,500',6.6,TEAL,'right',True)
    q.text(28,176,'Adapt.',6.6,PUR,'right',True)
    for j,ds in enumerate(DS):
        a=arow[j];b=brow[j]
        a.set(xlim=(-.5,8.5),ylim=(-.035,1.035));b.set(xlim=(-.5,8.5),ylim=(-.07,2.33))
        sub=means[means.dataset==ds];ad=sub.query('rule=="adaptive"').iloc[0]
        axis_text(a,-.5,1.18,ds,7.05,INK,'left',True)
        axis_text(a,8.5,1.18,'Adaptive '+span(ad.rank_min,ad.rank_max),6.35,PUR,'right',True)
        graticule(a,j,['0','0.25','0.5','0.75','1'])
        a.axvline(1,ls=(0,(2.2,1.8)),color=ORANGE,lw=1,zorder=2)
        u=np.arange(9)
        for n,(rule,c,m) in enumerate([('fixed',TEAL,'o'),('adaptive',PUR,'s')]):
            z=sub[sub.rule==rule].sort_values('pos_thr')
            f=g[(g.dataset==ds)&(g.rule==rule)]
            assert len(f)==45 and len(z)==9
            for _,rows in f.groupby('fold'):
                a.plot(u,rows.sort_values('pos_thr').macro_f1.to_numpy(),color=tint(c,.42),lw=.53,zorder=2)
            assert np.allclose(f.groupby('pos_thr').macro_f1.mean(),z.macro_f1)
            a.plot(u,z.macro_f1.to_numpy(),color=c,marker=m,ms=4.25 if n==0 else 3.4,
                   mew=.45,mec='white',lw=1.26,ls='-' if n==0 else (0,(3,1.25)),zorder=3+n)
            vals=z[['unique','multi','unassigned']].to_numpy()
            assert np.allclose(vals.sum(axis=1),1)
            base=np.repeat(1.26 if n==0 else 0.,9)
            for col,v in zip([UNIQUE,MULTI,NONE],vals.T):
                b.bar(u,v,width=.82,bottom=base,color=col,edgecolor='none')
                base+=v
            for k in np.where(z.selected_folds.to_numpy()==5)[0]:
                a.plot(k,z.macro_f1.iloc[k],'D',ms=7.5,mec=BLACK,mew=1.05,mfc='none',zorder=7)
                b.add_patch(Rectangle((k-.47,base[k]-1.04),.94,1.08,facecolor='none',edgecolor=BLACK,lw=.92))
                assert chosen.loc[ds].threshold==z.pos_thr.iloc[k]
        for i in u:
            for ax,y in [(a,-.145),(b,-.43)]:
                axis_text(ax,i,y,f'{(i+1)/10:.1f}',6.18,ORANGE if i==1 else MID,bold=i==1)
    for y in [112,205]:q.text(267,y,'Positive threshold',6.85,INK,'center',True)
    q.line(2,213,502,213)
    q.head(2,224,'c','Held-out calls after selection')
    q.text(310,224,'5,006 matched cells',6.7,MID,'right')
    q.head(325,224,'d','Candidate-set ARI bounds')
    q.key(3,238,UNIQUE,'Correct unique');q.key(75,238,WRONG,'Wrong unique');q.key(145,238,MULTI,'Multiple');q.key(198,238,NONE,'Unassigned')
    q.dot(334,238,'white','o',4.5,MID,.9);q.text(340,238,'Default',6.55,MID)
    q.line(392,238,407,238,BLUE,1.6)
    for x in [392,407]:q.line(x,234.8,x,241.2,BLUE,1.05)
    q.text(413,238,'Selected settings',6.55,MID)
    for x,label,al in [(3,'Dataset','left'),(62,'Cells','right'),(84,'maxRank','center'),(113,'Cutoff','center'),
                        (181,'All cells (%)','center'),(257,'Coverage','center'),(294,'Macro-F1','center'),
                        (370,'ARI','center'),(461,'Lower – upper','center')]:
        q.text(x,252,label,6.4,MID,al,True)
    q.line(2,259,502,259)
    for i,ds in enumerate(DS):
        s=chosen.loc[ds];y=268+14.6*i
        if i%2==0:q.box(2,y-7,500,14,LT)
        col=TEAL if s.rank_min==1500 else PUR
        q.text(3,y,ds,6.45,INK,b=True);q.text(62,y,f'{s.n:,}',6.6,MID,'right')
        q.text(84,y,span(s.rank_min,s.rank_max),6.48,col,'center',True)
        q.text(113,y,f'{s.threshold:.1f}',6.6,INK,'center',True)
        x=131
        for c,v in zip([UNIQUE,WRONG,MULTI,NONE],[s.correct,s.wrong,s.multi,s.unassigned]):
            q.box(x,y-4.4,100*v/s.n,8.8,c);x+=100*v/s.n
        assert abs(x-231)<1e-6
        q.text(257,y,f'{s.unique_coverage:.1%}',6.8,INK,'center',True)
        q.text(294,y,f'{s.macro_f1:.3f}',6.8,INK,'center',True)
        u,v=327+108*s.ari_lower,327+108*s.ari_upper
        q.line(327,y,u,y,'#ABC0D0',.85);q.dot(327,y,'white','o',4.6,MID,.88)
        q.line(u,y,v,y,BLUE,2.2)
        for x in [u,v]:q.line(x,y-3.65,x,y+3.65,BLUE,1.15)
        q.text(461,y,f'{s.lower_display:.4f} – {s.upper_display:.4f}',6.84,INK,'center',True)
    ticks(q,131,100,321,[0,25,50,75,100]);ticks(q,327,86.4,321,[0,'0.2','0.4','0.6','0.8'])
    q.line(317,220,317,332);q.line(2,338,502,338)
    q.head(2,349,'e','BATCH  ·  One parameter at a time')
    q.head(234,349,'f','IFNB  ·  Monocyte identity')
    q.text(502,349,'scGate output  ·  1,500 / 0.8',6.45,TEAL,'right',True)
    q.line(225,343,225,455)
    q.text(3,363,'Held-out cells with a unique call',6.55,MID);q.text(219,363,'n = 1,256',6.55,MID,'right')
    batch=scores.query('dataset=="BATCH" and fold=="pooled" and cohort=="Fig6"').set_index('arm')
    for x,label in [(3,'Setting'),(66,'maxRank'),(94,'Cutoff'),(153,'Unique (%)'),(207,'Cells')]:
        q.text(x,377,label,6.35,MID,'left' if x==3 else 'center',True)
    q.line(3,384,218,384)
    for i,(arm,label,col) in enumerate([('default','Default',MID),('rank_only','Rank only',PUR),('selected','Threshold only',TEAL)]):
        s=batch.loc[arm];y=395+18.5*i;end=114+77*s.unique_coverage
        q.text(3,y,label,6.3,INK,b=True)
        q.text(66,y,span(s.rank_min,s.rank_max),6.45,col,'center',True)
        q.text(94,y,f'{s.threshold:.1f}',6.55,INK,'center')
        if end+18<190:q.line(end+18,y,191,y,GR,1.7)
        q.line(114,y,end,y,col,2.25);q.dot(end,y,col,'o',5.6)
        q.text(end+5,y,f'{s.unique_coverage*100:.1f}',6.5,col,b=True)
        q.text(207,y,int(s['unique']),7,col,'center',True)
    ticks(q,114,77,443,[0,25,50,75,100])
    cols=['CD14 Mono','CD16 Mono','DC','unassigned']
    q.text(234,363,'Reference',6.4,MID,b=True)
    q.text(289,363,'Cells',6.4,MID,'center',True)
    for i,k in enumerate(cols):q.text(327+49*i,363,'Unassigned' if i==3 else k,6.2,MID,'center',True)
    for i,k in enumerate(cols[:2]):
        s=mono.loc[k];y=376+i*16
        q.text(234,y,k,6.65,INK,b=True);q.text(289,y,int(s.n),6.6,MID,'center')
        assert s[cols].sum()==s.n
        for j,name in enumerate(cols):
            v=int(s[name]);frac=v/s.n
            base=TEAL if i==j else BLUE if j==3 else ORANGE
            colour=LT if not v else tint(base,.15+.85*frac)
            q.box(303+49*j,y-6.7,48,13.4,colour,TEAL if i==j else 'none',.95)
            q.text(327+49*j,y,v,7.05,contrast(colour),'center',True)
    q.text(234,407,'CD14 Mono × CD16 Mono',6.65,INK,b=True)
    q.text(500,407,f'{int(s.cross_pairs):,} pairs',6.65,MID,'right')
    for i,(label,v,col) in enumerate([('Different outputs',s.separated,BLUE),('Different unique labels',s.separated_both_unique,PUR),('Both correctly named',s.both_correct,TEAL)]):
        y=419+13*i
        q.text(234,y,label,6.45,INK)
        q.box(305,y-3.1,110,6.2,LT)
        q.box(305,y-3.1,110*v/s.cross_pairs,6.2,col)
        q.text(456,y,f'{int(v):,}',6.55,INK,'right')
        q.text(500,y,f'{v/s.cross_pairs:.2%}',6.7,col,'right',True)
    q.export(1)

def diagnostic():
    d=read('rank_check');valid=read('rank_validation')
    assert d.shape[0]==504 and valid.scores.sum()==254799 and valid.n_mismatch_gt_1e_12.sum()==0
    chosen=sel();folds=read('training_grid_verified')
    ranks=['1500','1000','900','800','700','600','500','400','300','250','200','150','100','adaptive']
    assert set(ranks)==set(d.maxRank)
    a_cmap=LinearSegmentedColormap.from_list('gates',['#F3F8F8','#CBE9E4','#78C8BC','#269D91','#006E70','#004F53'])
    b_cmap=LinearSegmentedColormap.from_list('ari',['#F1F6FA','#D1E3F1','#83B2DC','#427FB9','#244E87','#0F2E57'])
    neg='#EE9652'
    q=Page(462)
    q.head(2,8,'a','UCell before smoothing at threshold 0.2')
    q.curve(192,8,ORANGE,'o','All gates active');q.curve(264,8,TEAL,'s','One active gate')
    q.line(340,3,340,13,PUR,.95,(0,(2.5,1.6)));q.text(345,8,'Adaptive median',6.55,MID)
    q.key(417,8,'#DFE8EE','Capped at 1,000')
    q.line(2,16,502,16)
    q.text(6,63,'Cells (%)',6.9,INK,'center',True,rotation=90,rotation_mode="anchor")
    arow=q.row('a',34,57,left=36)
    for j,ds in enumerate(DS):
        z=d.query('dataset==@ds and threshold==0.2 and maxRank!="adaptive"').copy()
        z['r']=z.maxRank.astype(int);z=z.sort_values('r')
        med=folds.query('dataset==@ds and rule=="adaptive"').maxRank.median()
        assert len(z)==13 and med>0
        ax=arow[j]
        ax.set(xlim=(70,1530),ylim=(-.04,1.04))
        ax.axvspan(1000,1500,fc='#E5EDF3',zorder=-1)
        ax.axvline(1000,c='#B2C8D6',lw=.55,zorder=1)
        ax.axvline(med,lw=1,ls=(0,(2.5,1.6)),c=PUR,zorder=2)
        axis_text(ax,70,1.19,ds,7.15,INK,'left',True)
        axis_text(ax,1530,1.19,'n = '+format(int(chosen.loc[ds].n),','),6.65,MID,'right')
        graticule(ax,j,[0,25,50,75,100])
        for met,clr,mk in [('all_active',ORANGE,'o'),('unique',TEAL,'s')]:
            ax.plot(z.r,z[met],color=clr,marker=mk,lw=1.22,ms=3.95,mew=.45,mec='white',zorder=4)
        for pos in [100,500,1000,1500]:
            axis_text(ax,pos+({100:23,1500:-27}.get(pos,0)),-.164,pos,6.35)
    q.text(267,108,'Requested maxRank',6.85,INK,'center',True)
    q.line(2,116,502,116)
    for l,yy,metric,title,cmap,high,hi in [
        ('b',127,'unique','Cells passing one gate',a_cmap,'100%',1),
        ('c',300,'ari','Candidate-set ARI',b_cmap,'0.8',.8)]:
        q.head(2,yy,l,title)
        if l=='c':
            q.key(99,yy,neg,'Negative')
            q.text(139,yy,'+  0 < ARI < .01',6.55,MID)
        q.key(195,yy,'white','Default',BLACK)
        q.key(245,yy,'white','Selected in scGate',PUR)
        q.text(371,yy,'0',6.5,MID,'right')
        # Vector colour keys share the same raw-value normalization as the matrices.
        for h in range(100):q.box(375+h*.99,yy-3,1.04,6,cmap(h/99))
        q.text(479,yy,high,6.5,MID)
        q.line(2,yy+8,502,yy+8)
        q.text(5,yy+84,'Requested maxRank',6.85,INK,'center',True,rotation=90,rotation_mode="anchor")
        q.text(268,yy+155,'Positive threshold',6.85,INK,'center',True)
        if l=='b':q.line(2,289,502,289)
        row=q.row(l,yy+23,115,left=36)
        for j,ds in enumerate(DS):
            ax=row[j]
            ax.set(xlim=(0,9),ylim=(14.32,0))
            axis_text(ax,4.5,-.87,ds,6.9,INK,bold=True)
            z=d.query('dataset==@ds').pivot(index='maxRank',columns='threshold',values=metric).loc[ranks]
            assert np.allclose(z.columns.to_numpy(),np.arange(1,10)/10)
            mat=z.to_numpy()
            assert np.all(np.isfinite(mat)) and np.array_equal(mat[0],mat[1])
            assert mat.max()<=hi and (l=='c' or mat.min()>=0)
            sel_r='1500' if chosen.loc[ds].rank_min==1500 else 'adaptive'
            sel_t=chosen.loc[ds].threshold
            labels={}
            for k,r in enumerate(ranks):
                y=k+(.32 if r=='adaptive' else 0.)
                if not j:
                    axis_text(ax,-.28,y+.5,'Adapt.' if r=='adaptive' else r,6.2,
                              PUR if r=='adaptive' else INK if r=='1500' else MID,
                              'right',r in ['adaptive','1500'])
                for i,val in enumerate(mat[k]):
                    c=cmap(float(val/hi)) if val>=0 else neg
                    default=r=='1500' and i==1
                    calibrated=r==sel_r and np.isclose(sel_t,(i+1)/10)
                    ax.add_patch(Rectangle((i+.008,y+.014),.984,.972,fc=c,ec='none'))
                    if default or calibrated:
                        ax.add_patch(Rectangle((i,y),1,1,fc='none',ec='white',lw=2,zorder=3,clip_on=False))
                        ax.add_patch(Rectangle((i,y),1,1,fc='none',ec=BLACK if default else PUR,lw=1.2,zorder=4,clip_on=False))
                    if i==1 or k in (0,13):
                        if val==0:txt='0'
                        elif l=='b':txt='<1' if val<.01 else f'{val*100:.0f}'
                        else:txt='−' if val<0 else '+' if val<.01 else f'{val:.2f}'.lstrip('0')
                        labels[(i,k)]=(i+.5,y+.51,txt,contrast(c),default or calibrated)
            # Keep each value separately selectable in PDF. Reading by column
            # prevents text extractors from interpreting the grid as long decimals.
            for key in sorted(labels):
                x,y,txt,col,bold=labels[key]
                axis_text(ax,x,y,txt,6.02,col,bold=bold)
            for i in range(9):
                axis_text(ax,i+.5,15.25,f'{(i+1)/10:.1f}',6.24,ORANGE if i==1 else MID,bold=i==1)
    q.export(2)

if __name__=='__main__':
    if len(sys.argv)==1 or '1' in sys.argv:native()
    if len(sys.argv)==1 or '2' in sys.argv:diagnostic()