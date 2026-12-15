"""Figure S4. Trace CellTypist cluster voting from paired reference types to cells.
Read the 64 type records and eight dataset summaries. Labels and predictions
are archived benchmark data. All summaries are paired and descriptive.
Run this module via render_v49.py.
"""
from pathlib import Path
from io import BytesIO
import json,sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image

import os
ROOT = Path(os.environ['V49_PLOT_DIR'])
OUT=ROOT/'figures'
QA=ROOT/'qa'
W,H=178*72/25.4,169*72/25.4
COL=(W-20)/2
NB='#15344D'
TEXT='#263F56'
MATTE='#456279'
RULE='#D7E3EB'
FAINT='#F0F5F9'
BLUE='#2467A6'
RUST='#D56628'
GOLD='#A74110'
TEAL='#087F83'
DARK='#03676B'
GRAY='#8197AD'
SEVEN='#85345B'
STYLE={'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
       'font.size':7,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'celltypist-s4-43',
       'figure.facecolor':'white','savefig.facecolor':'white','axes.unicode_minus':True}
DSET={'Baron_mouse':'Baron (mouse)'}
BN=['≤10','11–25','26–50','51–100','101–200','>200']
TYPES={'T_cell':'T cell','Dendritic':'Dendritic','activated_stellate':'Activated stellate',
       'fetal_replicating':'Fetal replicating','macrophage':'Macrophage',
       'CD4+ T Helper2':'CD4+ T helper 2','CD34+':'CD34+'}

def check():
    tb=pd.read_csv(ROOT/'source_data'/'SourceData_FigS4.csv')
    x=tb[tb.panel=='A–C'].copy()
    z=tb[tb.panel=='D'].copy()
    assert len(tb)==72 and len(x)==64 and len(z)==8
    assert not x.duplicated(['Dataset','Category']).any() and not z.Dataset.duplicated().any()
    assert set(x.Dataset)==set(z.Dataset)
    x['vanish']=x.vanish.eq(True)
    z['Other']=z.Changed-z.Lost-z.Rescued
    assert sum(z.N)==sum(x.Support)==6785 and z.Other.min()>=0
    assert np.array_equal(z[['Changed','Lost','Rescued','Other']].sum(),[790,483,194,113])
    assert np.array_equal(np.sign(x.TP_vote-x.TP_raw),x.status)
    assert np.array_equal((x.TP_vote==0)&(x.TP_raw>0),x.vanish)
    assert x.vanish.sum()==7 and x.loc[x.vanish,'Calls_vote'].sum()==0
    assert set(x.loc[x.vanish,'Category'])==set(TYPES)
    assert x.loc[x.vanish,'Support'].sum()==88 and x.loc[x.vanish,'TP_raw'].sum()==16
    assert np.array_equal(pd.cut(x.Support,[0,10,25,50,100,200,np.inf],labels=BN),x.bin)
    assert np.array_equal(x.status.value_counts().sort_index(),[40,8,16])
    for row in z.to_dict('records'):
        y=x[x.Dataset==row['Dataset']]
        assert row['N']==y.Support.sum()==y.Calls_raw.sum()==y.Calls_vote.sum()
        assert row['Categories']==len(y)
        assert y.TP_raw.sum()-y.TP_vote.sum()==row['Lost']-row['Rescued']
        for s,m in [('raw','Raw'),('vote','Voted')]:
            assert np.allclose(y['TP_'+s]/y.Support,y['Recall_'+s])
            assert np.isclose(y['TP_'+s].sum()/row['N'],row[m+' accuracy'])
            assert np.isclose(y['Recall_'+s].mean(),row[m+' BA'])
        assert np.isclose(row['acc_pp'],100*(row['Rescued']-row['Lost'])/row['N'])
        assert np.isclose(row['BA_pp'],y.delta_pp.mean())
        assert np.allclose(y.delta_pp,100*(y.Recall_vote-y.Recall_raw))
    return x,z

def text(a,x,y,s,sz=7,c=TEXT,align='left',b=False,**kw):
    return a.text(x,y,str(s),color=c,fontsize=sz,ha=align,va='center',rotation_mode=kw.pop('rotation_mode','anchor'),
                  fontweight='bold' if b else 'normal',clip_on=False,zorder=7,**kw)
def line(a,x,y,X,Y,c=RULE,w=.5,**kw):
    a.plot([x,X],[y,Y],color=c,lw=w,solid_capstyle='butt',zorder=1,**kw)
def rect(a,x,y,w,h,c):
    a.add_patch(Rectangle((x,y),w,h,fc=c,ec='none',lw=0,zorder=0))
def mark(a,x,y,m,c,ms=4,edge='white',ew=.3):
    a.plot([x],[y],ls='none',marker=m,ms=ms,mfc=c,mec=edge,mew=ew,zorder=4)
def legend(a,x,y,m,c,s,sz=6.7,edge='white',ew=.3):
    mark(a,x,y,m,c,4.9,edge,ew);text(a,x+5,y,s,sz)
def panel(fig,x,y,w,h,k,ttl):
    a=fig.add_axes([x/W,1-(y+h)/H,w/W,h/H],label=k)
    a.set(xlim=(0,w),ylim=(h,0));a.set_axis_off()
    text(a,.3,6,k,11,NB,b=True)
    text(a,14,6.5,ttl,8.5,NB,b=True)
    line(a,.5,16,w-.5,16,RULE,.75)
    return a
def head(a,x,y,title,c=MATTE,al='center'):
    text(a,x,y,title,6.65,c,al,True)
def fmt(x):
    return f'{x:+.1f}'.replace('-','−')

def types(a,x,z):
    legend(a,186,6.5,'o','white','Individual',edge=BLUE,ew=.85)
    legend(a,242,6.5,'v',RUST,'Lower')
    legend(a,291,6.5,'o',GRAY,'Equal')
    legend(a,335,6.5,'^',TEAL,'Higher')
    legend(a,392,6.5,'D',SEVEN,'No calls after voting')
    low=108
    y=lambda r:low-67*r
    start=30
    weights=[max(6.45*int(n),w) for n,w in zip(z.Categories,[58,34,38,27,38,46,36,53])]
    widths=np.array(weights)*(W-6-start-7*3.4)/sum(weights)
    for val in (0,25,50,75,100):text(a,26,y(val/100),val,6.6,MATTE,'right')
    text(a,5,74.5,'Recall (%)',7,NB,'center',True,rotation=90,rotation_mode='anchor')
    text(a,26,122,'Cells',6.6,MATTE,'right',True)
    for i,(nm,width) in enumerate(zip(z.Dataset,widths)):
        rows=x[x.Dataset==nm].sort_values(['Support','Category'])
        step=width/len(rows)
        mid=start+width/2
        text(a,mid,28,DSET.get(nm,nm),7.1,NB,'center',True)
        rect(a,start,36,width,76,FAINT if i%2==0 else '#FAFCFD')
        for g in (0,.25,.5,.75,1):
            line(a,start,y(g),start+width,y(g),'#C5D4DF' if g in (0,1) else RULE,.48)
        for j,q in enumerate(rows.itertuples()):
            X=start+(j+.5)*step
            A,B=y(q.Recall_raw),y(q.Recall_vote)
            m,c=('D',SEVEN) if q.vanish else (('v',RUST) if q.status<0 else (('^',TEAL) if q.status>0 else ('o',GRAY)))
            u,v=X-1.53,X+1.53
            line(a,u,A,v,B,c,.95)
            mark(a,u,A,'o','white',2.8,BLUE,.7)
            mark(a,v,B,m,c,3.65 if m!='D' else 3.2,'white',.2)
            text(a,X,123,int(q.Support),6.3,SEVEN if q.vanish else MATTE,'center',q.vanish,rotation=90,rotation_mode='anchor')
        start+=width+3.4

def support(a,x):
    legend(a,5,28,'D',SEVEN,'No calls (7)')
    legend(a,61,28,'v',RUST,'Other declines (33)')
    legend(a,137,28,'o',GRAY,'Equal (8)')
    legend(a,188,28,'^',TEAL,'Higher (16)')
    head(a,1,44,'Cells',al='left');head(a,114,44,'Dataset–type pairs')
    head(a,220,44,'Lower / all')
    for h,name in enumerate(BN):
        g=x[x.bin==name]
        totals=[g.vanish.sum(),((g.status<0)&~g.vanish).sum(),(g.status==0).sum(),(g.status>0).sum()]
        ypos=57+15.1*h
        if h%2==0:rect(a,.5,ypos-7.55,COL-1,15.1,FAINT)
        text(a,2,ypos,name,7)
        n=0
        for cnt,(m,col) in zip(totals,[('D',SEVEN),('v',RUST),('o',GRAY),('^',TEAL)]):
            for _ in range(cnt):
                mark(a,46+10.55*n,ypos,m,col,5.2 if m=='D' else 6.5)
                n+=1
        text(a,220,ypos,f'{sum(totals[:2])} / {len(g)}',7,TEXT,'center',True)
    line(a,1,142,COL-1,142)
    text(a,2,151,'All reference sizes',6.85,NB,b=True)
    text(a,220,151,f'{sum(x.status<0)} / {len(x)}',7,NB,'center',True)
    
def vanished(a,x):
    legend(a,129,6.5,'s',BLUE,'Correct')
    legend(a,184,6.5,'s','#BAD0E1','Missed')
    for pos,lbl in [(2,'Cell type'),(130,'Reference cells'),(190,'TP / n'),(226,'Recall')]:
        head(a,pos,28,lbl,al='left' if pos==2 else 'center')
    y=41
    for ds,rows in x[x.vanish].groupby('Dataset',sort=False):
        rect(a,.5,y-5.2,COL-1,10.4,'#E8F1F6')
        text(a,3,y,DSET.get(ds,ds),6.9,NB,b=True)
        for q in rows.itertuples():
            y+=11.7
            n=int(q.Support);tp=int(q.TP_raw)
            text(a,6,y,TYPES[q.Category],6.9)
            cols=14
            for ix in range(n):
                yp=y+(ix//cols-.5)*4.7 if n>cols else y
                rect(a,92+5.1*(ix%cols),yp-2,4.15,4,BLUE if ix<tp else '#BAD0E1')
            text(a,190,y,f'{tp}/{n}',6.9,NB,'center',True)
            text(a,226,y,f'{100*q.Recall_raw:.1f}%' if q.Recall_raw<1 else '100%',6.8,BLUE,'center',True)
        y+=12.2

def changed(a,z):
    legend(a,5,28,'s',RUST,'Correct to wrong')
    legend(a,89,28,'s',GRAY,'Wrong to wrong')
    legend(a,171,28,'s',TEAL,'Wrong to correct')
    head(a,1,42,'Dataset',al='left');head(a,82,42,'Changed / total')
    head(a,146,42,'Share (%)')
    for x,txt,c in zip([193,214,234],['Lost','Other','Gain'],[GOLD,MATTE,DARK]):head(a,x,42,txt,c)
    for j,row in enumerate(z.itertuples()):
        y=55+j*13.5
        if j%2==0:rect(a,0,y-6.75,COL,13.5,FAINT)
        text(a,2,y,DSET.get(row.Dataset,row.Dataset),6.85)
        text(a,82,y,f'{int(row.Changed)} / {int(row.N):,}',6.8,TEXT,'center')
        left=112
        for val,c,tc,u in zip([row.Lost,row.Other,row.Rescued],[RUST,GRAY,TEAL],[GOLD,MATTE,DARK],[193,214,234]):
            ww=68*val/row.Changed
            rect(a,left,y-3.8,ww,7.6,c)
            left+=ww
            text(a,u,y,int(val),6.8,tc,'center',True)
    line(a,.5,158,COL-.5,158)
    text(a,2,166,'Total',7,NB,b=True)
    text(a,82,166,f'{int(z.Changed.sum())} / {int(z.N.sum()):,}',7,NB,'center',True)
    left=112
    for field,c,tc,u in zip(['Lost','Other','Rescued'],[RUST,GRAY,TEAL],[GOLD,MATTE,DARK],[193,214,234]):
        n=int(z[field].sum())
        w=68*n/z.Changed.sum()
        rect(a,left,162,w,8,c)
        left+=w
        text(a,u,166,n,7,tc,'center',True)

def metrics(a,z):
    legend(a,91,28,'o',BLUE,'Accuracy')
    legend(a,147,28,'s',RUST,'Balanced accuracy')
    head(a,2,42,'Dataset',al='left');head(a,117,42,'Vote minus individual (pp)')
    head(a,198,42,'Acc.',BLUE);head(a,229,42,'BA',GOLD)
    X=lambda q:178+3.9*q
    for val in (-30,-20,-10,0):
        line(a,X(val),48.25,X(val),156.25,'#9CB3C6' if val==0 else RULE,.7 if val==0 else .45)
        text(a,X(val),165,str(val).replace('-','−'),6.6,MATTE,'center')
    for j,row in enumerate(z.itertuples()):
        y=55+j*13.5
        if j%2==0:rect(a,0,y-6.75,COL,13.5,FAINT)
        text(a,2,y,DSET.get(row.Dataset,row.Dataset),6.85)
        P,Q=X(row.acc_pp),X(row.BA_pp)
        line(a,P,y-2,Q,y+2,'#8DA5B8',1.1)
        mark(a,P,y-2,'o',BLUE,4.6)
        mark(a,Q,y+2,'s',RUST,4.4)
        text(a,198,y,fmt(row.acc_pp),7,BLUE,'center',row.acc_pp==z.acc_pp.min())
        text(a,229,y,fmt(row.BA_pp),7,GOLD,'center',row.BA_pp==z.BA_pp.min())
    
def main():
    QA.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    x,z=check()
    fig=plt.figure(figsize=(178/25.4,169/25.4))
    a=panel(fig,3,3,W-6,132,'a','CellTypist recall by reference type')
    b=panel(fig,3,140,COL,152,'b','Recall changes by population size')
    c=panel(fig,17+COL,140,COL,152,'c','Seven types with no calls')
    d=panel(fig,3,305,COL,171,'d','Cells with a different label after voting')
    e=panel(fig,17+COL,305,COL,171,'e','Cell and type weighting')
    types(a,x,z)
    support(b,x)
    vanished(c,x)
    changed(d,z)
    metrics(e,z)
    fig.canvas.draw()
    fig.savefig(OUT/'Figure_S4.pdf',metadata={'CreationDate':None})
    fig.savefig(OUT/'Figure_S4.svg',metadata={'Date':None})
    buf=BytesIO()
    fig.savefig(buf,format='png',dpi=600)
    with Image.open(buf)as im:
        assert im.getchannel('A').getextrema()==(255,255)
        im.convert('RGB').save(OUT/'Figure_S4.png',dpi=(600,600))
    plt.close(fig)
    print('S4 verified: 64 reference types, 8 datasets, 6785 cells, 790 changed, 483 lost, 113 other, 194 rescued.')

if __name__=='__main__':
    with mpl.rc_context(STYLE):
        main()
