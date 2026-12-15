"""Render Figure S5 from the archived summaries.

S5 compares abundance changes with the cells that changed identity. 
Every dot, bar and table entry is computed from the supplied CSVs; no jitter,
imputation, resampling, new classification or re-fitting is used.

Run from render_v49.py. Requires numpy, matplotlib, pandas, pillow, Arial or equivalent.
"""
import io
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from PIL import Image

import os
ROOT = Path(os.environ['V49_PLOT_DIR'])
SRC, OUT, QA = (ROOT / x for x in ("source_data", "figures", "qa"))
WIDTH_MM = 178.
W, H = WIDTH_MM,154.
INK, DIM, GUIDE = "#15344D", "#456079", "#D7E3EB"
BLUE, TEAL, ORANGE, PURPLE = "#2467A6", "#087F83", "#D56628", "#7952A8"
BERRY, DARK_ORANGE = "#94266A", "#B74B14"
NAVY, SILT = "#1D4663", "#DCE6EC"
DATASETS = ["Baron", "Baron_mouse", "BATCH", "Darmanis", "IFNB", "MARROW",
            "PANCREAS", "Silver", "Zhengmix4eq"]
DISPLAY = ["Baron human", "Baron mouse", *DATASETS[2:]]
ORDER = np.arange(9)
STYLE = {"font.family":"sans-serif","font.sans-serif":["Arial","Helvetica","DejaVu Sans"],
         "font.size":7.0, "text.color":INK, "xtick.color":DIM,"ytick.color":DIM,
         "axes.labelcolor":INK,"axes.linewidth":.5,"axes.edgecolor":"#8BA5B7",
         "xtick.major.size":2,"ytick.major.size":2, "xtick.major.width":.5,
         "ytick.major.width":.5, "xtick.major.pad":2.5, "ytick.major.pad":2.5,
         "axes.spines.top":False,"axes.spines.right":False, "axes.labelpad":3,
         "svg.fonttype":"none","svg.hashsalt":"s56","pdf.fonttype":42,"ps.fonttype":42,
         "figure.facecolor":"white","savefig.facecolor":"white"}

def blend(c, t):
    return (1-t) + t*np.asarray(to_rgb(c))

def canvas():
    return plt.figure(figsize=(W/25.4,H/25.4),dpi=300)

def axis(fig,x,y,w,h):
    return fig.add_axes([x/W, 1-(y+h)/H, w/W,h/H])

def txt(fig,x,y,s,color=INK,size=7.,bold=False,ha="left",**kw):
    return fig.text(x/W,1-y/H,s,color=color,fontsize=size,ha=ha,va="center",
                    fontweight="bold" if bold else "normal",**kw)

def mark(fig,x,y,shape,color,ms=4.1,open_=False):
    fig.add_artist(Line2D([x/W],[1-y/H],transform=fig.transFigure,marker=shape,
                   markersize=ms,markerfacecolor="white" if open_ else color,
                   markeredgecolor=color,markeredgewidth=.85 if open_ else 0))

def line(fig,x1,y1,x2,y2,color=GUIDE,lw=.6):
    fig.add_artist(Line2D([x1/W,x2/W],[1-y1/H,1-y2/H],color=color,lw=lw,
                          transform=fig.transFigure))

def block(fig,x,y,w,h,c):
    fig.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,color=c,lw=0,
                             transform=fig.transFigure))

def title(fig,x,y,k,name):
    txt(fig,x,y-.2,k,INK,11,True)
    txt(fig,x+5.3,y,name,INK,8.5,True)

def legend(fig,x,y,key,shape,c,open_=False):
    mark(fig,x,y,shape,c,4.1,open_)
    txt(fig,x+2.2,y,key,INK,7.)

def save(fig,k,axs):
    fig.canvas.draw()
    assert len(axs)==4
    for l,r in (axs[:2],axs[2:]):
        assert np.allclose(l.get_position().bounds[1:],r.get_position().bounds[1:])
    # Independent geometry audit on the two comparable pairs of panels.
    # Insets and quantitative labels are not separate evidence panels.
    fig.savefig(OUT/f"Figure_S{k}.pdf",metadata={"CreationDate":None})
    fig.savefig(OUT/f"Figure_S{k}.svg",metadata={"Date":None})
    buf=io.BytesIO()
    fig.savefig(buf,format="png",dpi=600)
    with Image.open(buf) as im:
        im.convert("RGB").save(OUT/f"Figure_S{k}.png",dpi=(600,600))
    plt.close(fig)

def track(fig,x,y,w,h,limit,ticks,xlab,labels=False):
    a=axis(fig,x,y,w,h)
    a.set(xlim=(-.035*limit,limit*1.035),ylim=(8.5,-.5),xticks=ticks,yticks=[],
          xlabel=xlab)
    a.spines["left"].set_visible(False)
    a.grid(axis="x",lw=.43,color=GUIDE,zorder=-3)
    a.set_axisbelow(True)
    for i in ORDER:
        a.hlines(i,0,limit,color="#E2EAF0",lw=.47,zorder=-2)
        if labels:
            txt(fig,x-3,y+(i+.5)*h/9,DISPLAY[i],size=6.85,ha="right")
    return a

def pair(a,lo,hi,col1,col2,observed=False):
    for j,(x,y) in enumerate(zip(lo,hi)):
        off=.125 if abs(y-x)<.066*np.ptp(a.get_xlim()) else 0
        if observed and x==y: off=0
        a.plot([x,y],[j-off,j+off],lw=1.25,color="#84A6B9",zorder=2)
        a.plot(x,j-off,"o",ms=6.35 if observed and x==y else 4.55,
               mec=col1 if observed else "white",mew=.9 if observed else .5,
               mfc="white" if observed else col1,zorder=3)
        a.plot(y,j+off,"s",ms=3 if observed and x==y else 4.35,
               mec="white",mew=.4,mfc=col2,zorder=4)

def bars(a,lo,hi,col1,col2):
    for dx,vals,c in [(-.17,lo,col1),(.17,hi,col2)]:
        a.barh(ORDER+dx,vals,height=.265,color=c,edgecolor="none")

def numbers(fig,x,y,h,vals,columns,colors,step=12.7,limit=None):
    for k,(c,v,label) in enumerate(zip(colors,vals,columns)):
        cx=x+k*step
        txt(fig,cx,y-3.0,label,c,6.45,True,"center")
        for i,value in enumerate(v):
            cy=y+(i+.5)*h/9
            tint=.045+.17*value/(limit if limit else max(v))
            block(fig,cx-(step-.75)/2,cy-h/18+.27,step-.75,h/9-.54,blend(c,tint))
            txt(fig,cx,cy,f"{value:.1f}",INK,6.9,False,"center")

def read5():
    frame=pd.read_csv(SRC/"SourceData_FigS5.csv")
    bytype=frame.loc[frame.panel=="A,B"]
    summary=frame.loc[frame.panel=="C,D"]
    assert (len(frame),len(bytype),len(summary))==(176,158,18)
    assert not bytype.duplicated(["Dataset","Workflow","Category"]).any()
    assert np.allclose(100*abs(bytype.Called-bytype.Support)/bytype.N,bytype.absolute_pp)
    assert np.allclose(100*(bytype.FN+bytype.FP)/bytype.N,bytype.membership_pct)
    assert (bytype.TP+bytype.FP==bytype.Called).all()
    assert (bytype.TP+bytype.FN==bytype.Support).all()
    for _,r in summary.iterrows():
        u=bytype[(bytype.Workflow==r.Workflow)&(bytype.Dataset==r.Dataset)]
        assert u.N.nunique()==1 and u.Support.sum()==u.N.iloc[0]==u.Called.sum()
        assert np.isclose(r.total_variation,u.absolute_pp.sum()/2)
        assert np.isclose(r.error_rate,u.membership_pct.sum()/2)
        assert np.isclose(r.offset_pp,r.error_rate-r.total_variation)
    return bytype,summary

def scatter_points(a,u,detail=False):
    for cohort,shape,c,size in [("Other","o",PURPLE,15),("Silver","D",ORANGE,21),
                                ("IFNB","s",TEAL,20)]:
        v=u[~u.Dataset.isin(["IFNB","Silver"])] if cohort=="Other" else u[u.Dataset==cohort]
        a.scatter(v.absolute_pp,v.membership_pct,s=size*(.52 if detail else 1),
                  marker=shape,color=c,linewidths=.36,edgecolors="white",zorder=4)

def treg(fig,x,r,method,color):
    txt(fig,x+1,68.65,"Silver Treg",size=7.3,bold=True)
    for sx,label,c in [(34,"Shared",NAVY),(52,"Missed",SILT),(70,"Extra",color)]:
        legend(fig,x+sx,68.65,label,"s",c)
    for y,total,label,c in [(74,r.Support,"Reference",SILT),(79,r.Called,method,color)]:
        txt(fig,x+1,y,label,color if label==method else INK,7,label==method)
        start=x+16
        for n,fc in [(r.TP,NAVY),(total-r.TP,c)]:
            w=57*n/r.Support
            block(fig,start,y-1.99,w,3.98,fc)
            txt(fig,start+w/2,y,f"{n:.0f}",INK if fc==SILT else "white",6.8,True,"center")
            start+=w
        txt(fig,start+1.2,y,f"{total:.0f}",size=6.8,bold=True)

def fig5():
    x,y=read5()
    fig=canvas()
    axs=[]
    methods=["scANVI","scSorter"]
    colors=[BERRY,TEAL]
    line(fig,89,1,89,82)
    line(fig,1,85,177,85)
    for sx,label,shape,c in [(24,"Silver","D",ORANGE),(40,"IFNB","s",TEAL),
                            (54,"Other datasets","o",PURPLE)]:
        legend(fig,sx,4,label,shape,c)
    for j,(method,color) in enumerate(zip(methods,colors)):
        base=j*90
        title(fig,base+1,4,"ab"[j],method)
        u=x[x.Workflow==method]
        assert len(u)==79 and u.Support.sum()==42481
        r=u[(u.Dataset=="Silver")&(u.Category=="CD4+/CD25 T Reg")].iloc[0]
        a=axis(fig,base+12,10,72,45.5)
        axs.append(a)
        a.fill_between([0,25],[0,25],25,color="#F2F7FA")
        a.plot([0,25],[0,25],lw=.8,ls=(0,(3,2)),color="#7B96A8")
        scatter_points(a,u)
        a.set(xlim=(-.6,25),ylim=(-.75,25),xticks=range(0,26,5),yticks=range(0,26,5),
              xlabel="Absolute abundance change (pp)",ylabel="Membership difference (%)")
        a.annotate("CD4+/CD25 T Reg",(r.absolute_pp,r.membership_pct),
                   xytext=(.38,20.2),size=6.8,ha="left",va="center",
                   arrowprops={"arrowstyle":"-","lw":.6,"shrinkB":3.2,"color":DIM})
        a.add_patch(Rectangle((0,0),3,3,lw=.6,ls=(0,(2,1)),fc="none",ec="#67859B",zorder=3))
        # Same near-origin window in both panels. No jitter, including exact coincidences.
        v=u[(u.absolute_pp<=3)&(u.membership_pct<=3)]
        assert len(v)==[59,52][j]
        b=axis(fig,base+61.8,35.0,21.4,15.6)
        b.plot([0,3],[0,3],lw=.65,ls=(0,(3,2)),color="#7B96A8")
        b.fill_between([0,3],[0,3],3,color="#F2F7FA")
        scatter_points(b,v,True)
        b.set(xlim=(-.13,3.1),ylim=(-.15,3.1),xticks=range(4),yticks=range(4))
        b.tick_params(labelsize=6.2,length=1.5,pad=1.6)
        txt(fig,base+83,31.9,f"Detail   ·   {len(v)} pairs",DIM,6.7,True,"right")
        treg(fig,base,r,method,color)
    txt(fig,118,4,"79 dataset–type pairs per workflow",DIM,7.)
    for j,(col,label,limit,ticks,xlab) in enumerate([
        ("total_variation","Cell composition",26,[0,5,10,15,20,25],"Total variation distance (%)"),
        ("offset_pp","Offsetting errors",40,[0,10,20,30,40],"Error rate minus total variation (pp)")]):
        title(fig,1+99*j,90,"cd"[j],label)
        a=track(fig,21+j*79,100,47.5,43,limit,ticks,xlab,labels=j==0)
        axs.append(a)
        wide=y.pivot(index="Dataset",columns="Workflow",values=col).loc[DATASETS]
        vals=[wide[m].to_numpy() for m in methods]
        (bars if j else pair)(a,*vals,*colors)
        numbers(fig,76+79*j,100,43,vals,methods,colors,step=13,limit=limit)
    legend(fig,54,90,"scANVI","o",BERRY)
    legend(fig,73,90,"scSorter","s",TEAL)
    save(fig,5,axs)

if __name__=="__main__":
    for path in [QA,OUT]: path.mkdir(exist_ok=True,parents=True)
    with mpl.rc_context(STYLE):
        fig5()

