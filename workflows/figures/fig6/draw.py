"""Render Figure 6 from archived native outcomes at the final print size.

The four rows compare partitions, reference agreement, cell-type resolution
and IFNB monocyte outputs, respectively. Values are descriptive.
"""
from itertools import pairwise
from zipfile import ZipFile, ZIP_DEFLATED

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Circle, PathPatch, Rectangle, Wedge
from matplotlib.path import Path as MplPath
import numpy as np
import pandas as pd
import pymupdf as pdf

from data import ROOT, METHODS, load_data
from metrics import analyse, DS
import evidence
import mono_data

WIDTH=488
HEIGHT=540
PT=172*72/25.4/WIDTH
STYLE={"font.family":["Arial","DejaVu Sans"],"font.size":5.6,"pdf.fonttype":42,
       "svg.fonttype":"none","svg.hashsalt":"eight-methods-v1","axes.unicode_minus":True,
       "savefig.facecolor":"white","figure.facecolor":"white"}
INK="#142F3D"; MUTED="#43606B"; RULE="#C8D7D9"; EMPTY="#DFE8E9"; BAND="#F1F5F5"
CLASS=("#233E90","#76245F","#00645C","#AA351D")
CM=tuple(c for c in CLASS for _ in range(2))
ACROSS="#397884"; KEEP="#464692"; SEP="#00776B"; MERGE="#B96027"
DELTA=LinearSegmentedColormap.from_list("difference",
    ["#1C4779","#70A5C1","#F7F5EF","#E6A468","#A3511C"],N=513)
OUT=ROOT/"source_data"


def prep():
    OUT.mkdir(exist_ok=True)
    t=load_data()
    a=analyse(t)
    matrix=t["summary"].copy()
    matrix["dataset"]=matrix.dataset.str.split("/").str[-1]
    mat=matrix.set_index(["method","dataset"])
    idx=pd.MultiIndex.from_product([METHODS,evidence.DS],names=mat.index.names)
    b=mat.loc[idx].copy()
    assert len(b)==64 and not b.isna().any().any()
    ari=b.adjusted_rand_index.to_numpy().reshape(8,8)
    outputs=b.n_output_patterns.to_numpy().reshape(8,8)
    k=b.n_reference_classes.to_numpy().reshape(8,8)
    assert (k==k[0]).all() and (b.n_cells.to_numpy().reshape(8,8)==a["n"]).all()
    diff=ari[1::2]-ari[::2]
    b["second_minus_first_ARI"]=np.repeat(diff,2,axis=0).ravel()
    b.to_csv(OUT/"B_method_reference.csv",encoding="utf-8-sig")
    c=evidence.dataframes(t)
    for name,frame in c.items():
        frame.to_csv(OUT/(name+".csv"),index=False,encoding="utf-8-sig")
    ifnb=c["C_dataset_pairs"].query('dataset=="IFNB"').copy()
    ifnb["different_type_merge_rate"]=ifnb.merged/ifnb.different_pairs
    assert np.allclose(ifnb.different_type_merge_rate,1-ifnb.separation)
    ifnb.to_csv(OUT/"B_IFNB_pair_rates.csv",index=False,encoding="utf-8-sig")
    d=mono_data.calculate(t)
    assert list(d[2].iloc[:10].total).count(0)==0 and d[2].iloc[:10].total.sum()==1049
    write_subtype_data(t,d)
    return a,(ari,outputs,k[0],diff),c,d


def tint(col,val):
    return 1-(1-np.asarray(to_rgb(col)))*val


class Pen:
    def __init__(self,fig,y,h):
        self.ax=fig.add_axes([0,1-(y+h)/HEIGHT,1,h/HEIGHT],xlim=(0,WIDTH),ylim=(h,0))
        self.ax.set_axis_off()
    def t(self,x,y,s,fs=5.85,col=INK,ha="left",bold=False,**kw):
        return self.ax.text(x,y,str(s),fontsize=fs,ha=ha,va="center",color=col,
                            fontweight="bold" if bold else "normal",zorder=7,**kw)
    def box(self,x,y,w,h,c,z=1):
        self.ax.add_patch(Rectangle((x,y),w,h,fc=c,ec="none",zorder=z))
    def wedge(self,x,y,r,a,b,w,c):
        self.ax.add_patch(Wedge((x,y),r,a,b,width=w,fc=c,ec="none",zorder=3))
    def arc(self,x,y,f,c,r=3.15):
        assert 0<=f<=1
        self.wedge(x,y,r,-90,270,r*.43,EMPTY)
        if f:self.wedge(x,y,r,-90,-90+f*360,r*.43,c)
    def ribbon(self,x,y,u,v,h,c):
        if not h:return
        z=(x+u)/2
        path=MplPath([(x,y),(z,y),(z,v),(u,v),(u,v+h),(z,v+h),(z,y+h),(x,y+h),(x,y)],
                     [1,4,4,4,2,4,4,4,79])
        self.ax.add_patch(PathPatch(path,fc=c,ec='none',zorder=2))

    def title(self,label,title,info):
        self.t(3,6,label,9.5,INK,bold=True)
        self.t(14,6,title,7.8,INK,bold=True)
        self.t(484,6,info,6.1,MUTED,"right")
        self.box(3,11,481,.58,"#9FBEC3")
    def header(self,x,y,tag,name):
        self.t(x,y,tag,6.7,INK,bold=True)
        self.t(x+11,y,name,6.2,INK,bold=True)
    def gradient(self,x,y,w,fun):
        for i in range(80):self.box(x+i*w/80,y-2,w/80+.02,4,fun(i/79))

from collections import Counter
from mono_data import FLOW_ORDER
from flows import STATE, _positions

def write_subtype_data(t,d):
    (direct,_,same),cohorts,_=d
    states=[]
    for ref,frame in zip(mono_data.SUBTYPES,cohorts):
        for m in frame:
            for z,n in frame[m].value_counts().items():
                states.append([ref,m,z,n])
    frame=pd.DataFrame(states,columns=["reference","method","display_state","cells"])
    frame.to_csv(OUT/"D_output_counts.csv",index=False)
    def separated(x,y):
        return len(x)*len(y)-sum(v*Counter(y)[k] for k,v in Counter(x).items())
    rows=[]
    cells=t["cells"]
    focus=cells[cells.dataset.str.endswith('/IFNB')&cells.reference.isin(mono_data.SUBTYPES)]
    for i,m in enumerate(METHODS):
        group=focus[focus.method==m]
        x,y=[group[group.reference==s].state for s in mono_data.SUBTYPES]
        n=len(x)*len(y)
        assert n==199045 and separated(x,y)==n-same[i]
        rows.append([m,"full",len(set(x)|set(y)),n,n-same[i],100*(n-same[i])/n])
    x,y=[frame["AUCell"] for frame in cohorts]
    count=separated(x,y)
    assert rows[4][4]-count==38047 and rows[6][4]==195030 and rows[7][4]==235
    rows.append(["AUCell","focal",len(set(x)|set(y)),n,count,100*count/n])
    assert rows[4][2]==74 and rows[-1][2]==4
    pd.DataFrame(rows,columns=["method","representation","patterns","pairs","separated","percent"]).to_csv(OUT/"D_separation.csv",index=False)
    with ZipFile(OUT/"SourceData_Fig6.zip","w",compression=ZIP_DEFLATED) as z:
        for f in sorted(OUT.glob('*.csv')):z.write(f,f.name)

def fg(col):
    rgb=np.array(to_rgb(col))
    lum=np.dot(np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4),[.2126,.7152,.0722])
    return "white" if lum<.18 else "#081E2A"

def panel_a(p,a):
    p.title("a","Agreement between workflows","8 datasets     ·     6,785 matched cells     ·     28 workflow pairs")
    p.header(3,17.4,"a1","Mean adjusted Rand index (ARI)")
    p.t(253,17.4,"Bold   highest in row",5.65,MUTED,"right")
    p.header(263,17.4,"a2","Within-group minus cross-group ARI")
    p.gradient(411,17,54,DELTA)
    p.t(408,17,"−0.8",5.6,MUTED,"right")
    p.t(468,17,"+0.8",5.6,MUTED)
    p.t(438,22.1,"0",5.6,MUTED,"center")
    top=47;dy=8.35
    xx=45; w=(254-xx)/8
    ww=(484-262)/8

    gaps=a['peer']-a['cross']
    assert ((gaps>0).sum(),(gaps<0).sum(),(gaps==0).sum())==(49,11,4)
    assert abs(gaps).max()<.8
    p.t(6,39.8,"Workflow",6.1,INK,bold=True)
    for j,m in enumerate(METHODS):
        x=xx+(j+.5)*w
        yy=29+10*(j%2)
        p.t(x,yy,m,5.72,INK,"center",True)
        p.box(x-.32,yy+4,.64,41-yy,CM[j])
        p.box(x-w/2+.5,45,w-1,1,CM[j])
        u=262+(j+.5)*ww
        p.t(u-3*(j==7),yy,DS[j],5.7,INK,"center",True)
        p.box(u-.32,yy+4,.64,41-yy,MUTED)
        p.box(u-ww/2+.4,45,ww-.8,.85,MUTED)
    for i,m in enumerate(METHODS):
        y=top+i*dy
        cy=y+dy/2
        p.box(3,y+.4,1.8,dy-.8,CM[i])
        p.t(6.7,cy,m,5.94,INK,bold=True)
        if i%2:p.box(5,y,249,dy,BAND,0)
        for j in range(8):
            x=xx+j*w
            if i==j:
                p.box(x+.5,y+.2,w-1,dy-.4,"#E9EFEF")
                p.t(x+w/2,cy,"–",6,MUTED,"center")
            else:
                v=a['mean'][i,j]
                peer=i//2==j//2
                if peer:p.box(x+.35,y+.15,w-.7,dy-.3,tint(CM[i],.14))
                p.arc(x+4.5,cy,v,CM[i] if peer else ACROSS,3)
                p.t(x+9,cy,f"{v:.3f}",5.65,INK,bold=v==a['mean'][i,a['partners'][i][0]])
            u=262+j*ww
            dv=gaps[j,i]
            label="0" if dv==0 else f"{dv:+.3f}" if abs(dv)<.01 else f"{dv:+.2f}"
            color=DELTA(.5+dv/1.6)
            p.box(u+.35,y+.28,ww-.7,dy-.56,color)
            p.t(u+ww/2,cy,label.replace("-","−"),5.8,fg(color),"center")
        if i%2==1 and i!=7:p.box(3,y+dy-.18,251,.36,RULE)
    for j,(xx,lab) in enumerate(zip([3,116,198,325],["A   Learned discriminant","B   Class model","C   Evidence aggregation","D   Conditional text generation"])):
        p.box(xx,117,5,4.5,CLASS[j])
        p.t(xx+7.5,119.2,lab,6.1,INK,bold=True)

def panel_b(p,b):
    ari,num,k,diff=b
    p.title("b","Agreement with reference cell types","Arcs and decimals   ARI      ·      Bold integers   distinct outputs      ·      K   reference types")
    p.header(3,17.4,"b1","Reference ARI and output counts")
    p.header(385,17.4,"b2","Within-group ΔARI")
    x0=54; dx=(379-x0)/8; top=39; dy=8.68
    p.t(3,26,"Group",5.6,MUTED)
    p.t(17.6,34,"Workflow",5.8,INK,bold=True)
    for i,ds in enumerate(DS):
        x=x0+i*dx
        if ds=="IFNB":p.box(x+.3,22,dx-.6,87.6,"#DFEFED",.5)
        p.t(x+dx/2,26,ds,5.9,INK,"center",True)
        p.t(x+dx/2,33.4,f"K = {k[i]}",5.8,MUTED,"center")
    for i,m in enumerate(METHODS):
        y=top+i*dy
        if i%2==0:
            p.box(3,y-.45,376,.45,RULE)
            p.box(3,y+.7,2,2*dy-1.6,CM[i])
            p.t(9.4,y+dy,"ABCD"[i//2],6.4,INK,"center",True)
        p.t(17.6,y+dy/2,m,5.8,INK,bold=True)
        for j in range(8):
            x=x0+j*dx
            p.arc(x+5,y+dy/2,ari[i,j],CM[i],3.22)
            p.t(x+17.9,y+dy/2,f"{ari[i,j]:.3f}",5.8,INK,"center")
            p.t(x+33.8,y+dy/2,num[i,j],6.15,INK,"center",True)
    p.box(381,15,.5,94,RULE)
    cx,cy=434,62
    p.t(cx,26,"Second minus first",5.9,MUTED,"center")
    assert abs(diff).max()<=.8
    for j in range(4):
        a=-90+90*j
        rad=np.deg2rad(a+45)
        for i in range(8):
            y=5+(i+1)*3.25
            p.wedge(cx,cy,y,a+.65,a+89.35,3.08,DELTA(.5+diff[j,i]/1.6))
        p.t(cx+42*np.cos(rad),cy+42*np.sin(rad),"ABCD"[j],7.1,INK,"center",True)
    for rr in (21.25,24.5):p.ax.add_patch(Circle((cx,cy),rr,ec=MUTED,fc="none",lw=.32,zorder=4))
    p.t(cx,cy,"Δ",6.5,INK,"center",True)
    p.gradient(407,98,54,DELTA)
    p.t(404,98,"−0.8",5.6,MUTED,"right")
    p.t(464,98,"+0.8",5.6,MUTED)
    p.t(cx,105.2,"0",5.6,MUTED,"center")

def pct(f):
    if f in (0,1):return str(int(f*100))
    if f<.0005:return "<0.1"
    if f>.9995:return ">99.9"
    return f"{100*f:.1f}"

def pair_flow(p,d,ds,y):
    a,b=evidence.CASES[ds]
    z=d["C_type_pairs"]
    sub=z[z.dataset==ds].set_index(["method","reference"])
    nj=[int(sub.loc[(METHODS[0],s),"n"]) for s in (a,b)]
    n=nj[0]*nj[1]
    records=d["C_pair_ribbons"]
    links=records[records.dataset==ds].set_index(["method1","method2","from_state","to_state"]).n_pairs
    p.header(209,y,'c2' if ds=='Silver' else 'c3',f"{ds}    {a}  ×  {b}")
    p.t(484,y,f"{nj[0]} × {nj[1]}  =  {n:,} pairs",5.7,MUTED,"right")
    xs=np.linspace(226,467,8)
    pos=np.empty((8,2))
    colors=(SEP,MERGE)
    scale=15/n
    for i,m in enumerate(METHODS):
        x=xs[i]
        p.t(x,y+8,m,5.53,INK,"center",True)
        p.box(x-16.5,y+11.65,33,.8,CM[i])
        for j,ref in enumerate((a,b)):
            f=sub.loc[(m,ref),"retention"]
            p.box(x-14.3,y+14+j*6.8,28.6,6.25,tint(KEEP,.05+.95*f))
            p.t(x,y+17.1+j*6.8,pct(f),5.55,fg(tint(KEEP,.05+.95*f)),"center")
        merged=int(sub.loc[(m,a),"merged"])
        top=y+29
        for k,qty in enumerate((n-merged,merged)):
            h=qty*scale
            pos[i,k]=top
            if h:p.box(x-1.3,top,2.6,h,colors[k],4)
            top+=h+3.2
        p.t(x,y+51.6,pct((n-merged)/n),5.8,"#005E54","center",True)
    for i,(a,b) in enumerate(pairwise(METHODS)):
        right=pos[i+1,:].copy()
        for j,u in enumerate(("Separated","Merged")):
            start=pos[i,j]
            for k,v in enumerate(("Separated","Merged")):
                h=scale*links[a,b,u,v]
                p.ribbon(xs[i]+1.3,start,xs[i+1]-1.3,right[k],h,tint(colors[j],.63))
                start+=h
                right[k]+=h

def panel_c(p,d):
    p.title("c","Cell-type boundaries","")
    p.gradient(112,6,36,lambda x:tint(KEEP,.05+.95*x))
    p.t(110,6,"0",5.6,MUTED,'right')
    p.t(151,6,"100",5.6,MUTED)
    for x,col,cap in ((171,KEEP,"Same type retained"),(280,SEP,"Different types separated"),(408,MERGE,"Merged")):
        p.box(x,4,5,4,col)
        p.t(x+7.5,6,cap+" (%)",5.8,INK)
    p.header(3,17.4,"c1","All pairs by dataset")
    p.t(200,17.4,"Datasets as in b1",5.6,MUTED,'right')
    left=42; w=(201-left)/8; start=28; dy=12.85
    p.t(6.7,24,"Workflow",5.6,MUTED)
    for i in range(8):p.t(left+w*(i+.5),24,i+1,5.6,INK,"center",True)
    table=d["C_dataset_pairs"].set_index(["method","dataset"])
    for j,m in enumerate(METHODS):
        y=start+j*dy
        if j%2==0:p.box(3,y,198,dy,BAND,0)
        p.box(3,y+.55,1.6,dy-1.1,CM[j])
        p.t(6.7,y+dy/2,m,5.72,INK,bold=True)
        for k,s in enumerate(evidence.DS):
            row=table.loc[(m,s)]
            x=left+k*w
            for v,f in enumerate([row.retention,row.separation]):
                cy=y+(v+.5)*dy/2
                p.arc(x+3,cy,f,(KEEP,SEP)[v],2.4)
                p.t(x+6.5,cy,pct(f),5.55,INK)
    p.box(205,15,.5,116,RULE)
    pair_flow(p,d,"Silver",17.4)
    p.box(209,74.75,275,.45,RULE)
    pair_flow(p,d,"IFNB",81.5-2.2)


def monocytes(p,frame,level,top,height):
    tag=("14","16")[level]
    p.box(201,top+height/2-8,1.6,16,STATE[tag])
    p.t(204.5,top+height/2-4,"CD"+tag,6,INK,bold=True)
    p.t(204.5,top+height/2+3.5,"Mono",6,INK,bold=True)
    nodes,unit=_positions(frame,top,height)
    xs=dict(zip(nodes,np.linspace(238,467,8)))
    assert list(frame.columns)==list(xs)
    for left,right in pairwise(frame):
        joint=Counter(zip(frame[left],frame[right]))
        v={k:y for k,(y,h,n) in nodes[right].items()}
        for code,(y,h,n) in nodes[left].items():
            cursor=y
            for to in nodes[right]:
                span=joint[code,to]*unit
                if span>0:
                    p.ribbon(xs[left]+1.1,cursor,xs[right]-1.1,v[to],span,tint(STATE[code],.57))
                    cursor+=span
                    v[to]+=span
            assert np.isclose(cursor,y+h)
        for code,(y,h,n) in nodes[right].items():
            assert np.isclose(v[code],y+h)
    for j,(method,entries) in enumerate(nodes.items()):
        x=xs[method]
        if level==0:
            p.t(x,26,method,5.53,INK,"center",True)
            p.box(x-15.8,29.9,31.6,.83,CLASS[FLOW_ORDER[j]//2])
        centres=[y+h/2 for y,h,_ in entries.values()]
        centres[0]=max(top+2.8,centres[0])
        for i in range(1,len(centres)):
            centres[i]=max(centres[i],centres[i-1]+7)
        centres[-1]=min(top+height-2.8,centres[-1])
        for i in range(len(centres)-2,-1,-1):
            centres[i]=min(centres[i],centres[i+1]-7)
        for (code,(y,h,n)),yc in zip(entries.items(),centres):
            p.box(x-1.1,y,2.2,h,STATE[code],4)
            shown="All 13" if method=="scGate" else code
            p.t(x+2.1*(method=="scGate"),yc,f"{shown} · {n}",5.58,INK,"center",True,
                bbox={"facecolor":"white","edgecolor":"none","alpha":.97,"pad":.26})

def panel_d(p,d):
    (direct,_,_),cohorts,_=d
    n14,n16=map(len,cohorts)
    p.title("d","IFNB monocytes",f"{n14} CD14 Mono   ×   {n16} CD16 Mono     ·     {n14*n16:,} cross-subtype pairs")
    p.header(3,17.4,"d1","Row merges, column separates (%)")
    p.gradient(147,17.4,32,lambda x:tint("#006B68",x))
    p.t(144,17.4,"0",5.55,MUTED,"right")
    p.t(181,17.4,"100",5.55,MUTED)
    p.box(197,15,.5,108,RULE)
    p.header(201,17.4,"d2","Outputs for individual cells")
    p.t(484,17.4,"Output label · number of cells",5.8,MUTED,"right")
    p.t(201,26,"Ref.",5.6,MUTED)
    left,y0=43,46
    w,h=(192-left)/8,9.45
    for j,m in enumerate(METHODS):
        x=left+j*w
        yy=28+10*(j%2)
        p.t(x+.5*w-4.6*(j>=6),yy,m,5.54,INK,"center",True)
        p.box(x+.5*w-.32-5.1*(j==6),yy+4,.64,40.85-yy,CM[j])
        p.box(x+.5,y0-1.15,w-1,.76,CM[j])
    for i,m in enumerate(METHODS):
        y=y0+i*h
        p.box(3,y+.55,1.55,h-1.1,CM[i])
        p.t(6.4,y+h/2,m,5.68,INK,bold=True)
        for j,f in enumerate(direct[i]):
            x=left+j*w
            if i==j:
                color,ink,label = "#EDF2F3",MUTED,"–"
            else:
                color=tint("#006B68",f)
                ink=fg(color)
                label="<0.1" if 0<f<.001 else f"{100*f:.1f}".removesuffix(".0")
            p.box(x+.22,y+.23,w-.44,h-.46,color)
            p.t(x+w/2,y+h/2,label,5.72,ink,"center",True)
    monocytes(p,cohorts[0],0,32,43)
    p.box(201,76.5,283,.48,RULE)
    monocytes(p,cohorts[1],1,78,43)
    p.box(3,123.2,481,.45,RULE)
    sep=pd.read_csv(OUT/"D_separation.csv")
    projection=sep.loc[sep.method.eq("AUCell")].set_index("representation")
    full=projection.loc["full"]
    focal=projection.loc["focal"]
    p.header(3,129.2,"d3","Pairs separated (%)")
    p.t(201,129.2,"AUCell",6.3,INK,bold=True)
    p.t(228,129.2,f"{int(full.patterns)} full sets",5.95,INK)
    p.t(264,129.2,f"{full.percent:.2f}%",6,INK,bold=True)
    p.t(295,129.2,f"{int(focal.patterns)} focal states",5.95,INK)
    p.t(339,129.2,f"{focal.percent:.2f}%",6,INK,bold=True)
    p.t(484,129.2,f"{int(full.separated-focal.separated):,} fewer pairs",5.95,MUTED,"right")
    for i,m in enumerate(METHODS):
        assert sep.method.iloc[i]==m
        x=4+60*i
        f=sep.percent.iloc[i]/100
        p.t(x+29,139.2,m,5.93,INK,"center",True)
        p.box(x+2,144,54,3,EMPTY)
        p.box(x+2,144,54*f,3,CM[i],2)
        p.t(x+29,152.4,f"{f*100:.2f}",6,INK,"center",True)
    p.box(3,157,481,.45,RULE)
    for x,label in [(3,"14 / 16   CD14 / CD16 Mono"),(86,"Mono   Monocytes"),(146,"NC   Non-classical Monocytes"),(238,"DC   Dendritic Cells"),(307,"pDC   Plasmacytoid Dendritic Cells"),(415,"All 13   All candidates")]:
        p.t(x,162.5,label,5.63,MUTED)

def draw(values):
    fig=plt.figure(figsize=(WIDTH*PT/72,HEIGHT*PT/72))
    for fn,y,h,d in zip([panel_a,panel_b,panel_c,panel_d],[0,124,235,371],[123,110,135,168],values):
        fn(Pen(fig,y,h),d)
    fig.canvas.draw()
    return fig

def render():
    assert (ROOT/"metadata"/"claim_to_evidence_matrix.tsv").exists()
    (ROOT/"qa").mkdir(exist_ok=True)
    with mpl.rc_context(STYLE):
        fig=draw(prep())
        try:
            for ext in ("pdf","svg"):
                fig.savefig(ROOT/("Figure_6."+ext),metadata={"Title":"Partition agreement and monocyte separation across eight workflows"})
            fig.savefig(ROOT/"Figure_6.png",dpi=600,transparent=False)
        finally:
            plt.close(fig)
    with pdf.open(ROOT/"Figure_6.pdf") as doc:
        doc[0].get_pixmap(dpi=300,alpha=False).save(ROOT/"qa"/"preview.png")

if __name__=="__main__":
    render()
