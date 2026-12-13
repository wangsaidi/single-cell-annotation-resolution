"""Pre-smoothing UCell sensitivity on the same 5,006 cells. Distinct from native calls."""
from plot import Canvas, load, DS, INK, TEXT, RULE, GOLD, ADAPT, DEEP, FIX, UNIQUE, PALE, tone
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from rank_check import CAPS

def diagnostic():
    tab=load('rank_check')
    assert tab.shape[0]==504
    valid=load('rank_validation')
    assert valid.scores.sum()==254799 and valid.n_mismatch_gt_1e_12.sum()==0
    q=Canvas(454)
    q.title(4,8,'a','UCell scores before smoothing at threshold 0.2')
    for x,col,mk,label in [(206,GOLD,'o','All gates active'),(280,FIX,'s','One active gate')]:
        q.line(x,8,x+10,8,col,1.15);q.dot(x+5,8,col,mk,3.3);q.t(x+14,8,label,6,TEXT)
    q.line(365,4.5,365,11.5,ADAPT,.9,ls='--');q.t(370,8,'Median adaptive rank',6,TEXT)
    q.line(4,15,516,15)
    q.t(7,63,'Cells (%)',6.3,INK,'center',True,rotation=90)
    q.t(516,8,'n = 5,006',6,TEXT,'right')
    ranks=list(map(str,CAPS[:-1]))[::-1]+['adaptive']
    val=LinearSegmentedColormap.from_list('fraction',['#EFF4F6','#B7DEDC','#60B2AB','#007B76','#004D50'])
    ari=LinearSegmentedColormap.from_list('agreement',['#F0F4F8','#CDDCEE','#81A5CD','#4566A3','#142F60'])
    for letter,yy,title,bar,hi,unit in [('b',123,'One active gate before smoothing',val,1,'%'),('c',292,'Candidate-set ARI before smoothing',ari,.8,'')]:
        q.title(4,yy,letter,title)
        if letter=='c':
            q.key(164,yy,'#DB8A42','ARI < 0')
        else:q.t(164,yy,'Values in %',5.8,TEXT)
        q.box(219,yy-2.9,6,5.8,'white',4,INK,.95)
        q.t(229,yy,'Default request',5.9,TEXT)
        q.box(292,yy-2.9,6,5.8,'white',4,ADAPT,.9)
        q.t(302,yy,'Native selection',5.9,TEXT)
        for i in range(100):
            q.box(374+1.14*i,yy-2.8,1.2,5.6,bar(i/99))
        q.t(371,yy,'0',5.8,TEXT,'right');q.t(492,yy,'100%' if unit else '0.8',5.8,TEXT)
        q.line(4,yy+7,516,yy+7)
        q.t(5.9,yy+82,'Requested maxRank',6.2,INK,'center',True,rotation=90)
        q.t(272,yy+154,'Positive threshold',6.2,INK,'center',True)
    for j,ds in enumerate(DS):
        d=tab[tab.dataset==ds]
        x=32+122*j;w=114;top=31;h=60
        t=d[(d.threshold==.2)&(d.maxRank!='adaptive')].copy()
        t['r']=t.maxRank.astype(int)
        t=t.sort_values('r')
        sel=load('selected_summary').query('cohort=="Fig6" and dataset==@ds').iloc[0]
        adapt=load('training_grid_verified').query('dataset==@ds and rule=="adaptive"').maxRank.median()
        q.t(x,22,ds,6.9,INK,bold=True)
        q.t(x+w,22,'n = '+format(int(sel.n),','),6,TEXT,'right')
        xf=lambda v:x+2+(v-100)*(w-4)/1400
        yf=lambda v:top+h*(1-v)
        q.box(xf(1000),top,xf(1500)-xf(1000),h,PALE,0)
        for z in [0,.25,.5,.75,1]:
            q.line(x,yf(z),x+w,yf(z),RULE if z in [0,1] else '#DDE7EA',.4)
            if not j:q.t(x-3,yf(z),int(z*100),5.7,TEXT,'right')
        q.line(xf(adapt),top,xf(adapt),top+h,ADAPT,.85,z=4,ls=(0,(2.5,1.6)))
        q.t(xf(1250),yf(.52),'Capped',5.8,TEXT,'center')
        for v in [100,500,1000,1500]:
            q.line(xf(v),yf(0),xf(v),yf(0)+2,TEXT,.4)
            q.t(xf(v)+(2 if v==100 else -3 if v==1500 else 0),yf(0)+7,v,5.65,TEXT,'center')
        for met,clr,mk in [('all_active',GOLD,'o'),('unique',FIX,'s')]:
            q.ax.plot(xf(t.r),yf(t[met]),lw=1.15,color=clr,zorder=5)
            for a,b in zip(t.r,t[met]):q.dot(xf(a),yf(b),clr,mk,3.35)
        for yy,metric,palette in [(123,'unique',val),(292,'ari',ari)]:
            q.t(x+w/2,yy+13.5,ds,6.4,INK,'center',True)
            mat=d.pivot(index='maxRank',columns='threshold',values=metric).loc[ranks].to_numpy()
            assert np.allclose(mat[0],mat[1],rtol=0,atol=0)
            dx=w/9;dy=8.25
            for k,(r,z) in enumerate(zip(ranks,mat)):
                ty=yy+20.8+dy*k+(2.3 if r=='adaptive' else 0)
                if j==0:
                    q.t(x-2.9,ty,'Adapt.' if r=='adaptive' else r,5.55,
                        ADAPT if r=='adaptive' else INK if r=='1500' else TEXT,'right',r in ['adaptive','1500'])
                for i,v in enumerate(z):
                    u=x+(i+.5)*dx
                    f=v if metric=='unique' else v/.8
                    fc=palette(f) if v>=0 else '#DB8A42'
                    q.box(u-dx/2+.12,ty-dy/2+.13,dx-.24,dy-.26,fc)
                    ref=(r=='1500' and i==1)
                    calibrated=(r==('1500' if sel.rank_min==1500 else 'adaptive') and i+1==round(10*sel.threshold))
                    if ref or calibrated:
                        q.box(u-dx/2+.1,ty-dy/2+.1,dx-.2,dy-.2,'none',5,'white',1.6)
                        q.box(u-dx/2,ty-dy/2,dx,dy,'none',6,INK if ref else ADAPT,.87)
                    if metric=='unique' and v>0:
                        q.t(u,ty,'<1' if v<.01 else f'{v*100:.0f}',5.25,'white' if f>.57 else INK,'center')
                    elif metric=='unique':
                        q.t(u,ty,'0',5.15,INK if ref else '#738891','center')
                    elif metric=='ari' and (i==1 or k in [0,13] or calibrated):
                        label='0' if v==0 else ('−' if v<0 else '<.01' if v<.01 else f'{v:.2f}'.lstrip('0'))
                        q.t(u,ty,label,5.15,'white' if f>.56 else INK,'center')
            for i in range(9):q.t(x+(i+.5)*dx,yy+139.4,f'{(i+1)/10:.1f}',5.7,GOLD if i==1 else TEXT,'center',i==1)
        if j:
            for a,b in [(19,102),(133,267),(302,436)]:q.line(x-4,a,x-4,b,RULE,.45)
    q.t(272,108,'Requested maxRank',6.3,INK,'center',True)
    q.line(4,115,516,115,RULE,.6);q.line(4,284,516,284,RULE,.6)
    q.export('scGate_rank_diagnostic')
if __name__=='__main__':diagnostic()
