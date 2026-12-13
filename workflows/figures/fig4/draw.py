"""Rebuild the Figure 4 panels from matched native marker outputs."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.markers import MarkerStyle
from matplotlib.path import Path as Curve
from matplotlib.patches import Rectangle,Polygon,PathPatch
from matplotlib.colors import to_rgb,LinearSegmentedColormap
from evidence import *
root=BASE
sd=root/'source_data';qa=root/'qa'
for f in (sd,qa):f.mkdir(exist_ok=True)
matrix=pd.read_csv(root/'metadata/claim_to_evidence_matrix.tsv',sep='\t')
assert matrix.shape==(19,85)
A,B,C,flows,gap,edges=load(sd)
width_mm=172
height_mm=190
W,H=width_mm*72/25.4,height_mm*72/25.4
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
 'svg.fonttype':'none','pdf.fonttype':42,'font.size':6.1,'svg.hashsalt':'fig4','savefig.facecolor':'white'})
fig=plt.figure(figsize=(W/72,H/72),dpi=300)
ink,dim,line='#172F40','#425965','#B9CCD3'
teal,blue,orange='#00685F','#1C5787','#A74112'
MC=[blue,orange]
states=['#BCC8C9','#C58B9B','#19786E','#688CA5','#BBA084']
cmap=LinearSegmentedColormap.from_list('gap',[orange,'#F7F6F1',blue])
def t(x,y,label,sz=5.8,c=ink,ha='left',b=False,style='normal',**kw):
    return ax.text(x,y,label,fontsize=sz,color=c,ha=ha,va='center',weight='bold' if b else 'normal',fontstyle=style,clip_on=False,**kw)
def r(x,y,w,h,c):
    if w>0 and h>0:ax.add_patch(Rectangle((x,y),w,h,fc=c,ec='none'))
def l(x,y,u,v,c=line,w=.4,**kw):
    ax.plot([x,u],[y,v],c=c,lw=w,solid_capstyle='butt',**kw)
def point(x,y,c,m='o',size=3.1,ec='none',w=0):
    ax.plot(x,y,marker=m,ms=size,mfc=c,mec=ec,mew=w,ls='none',clip_on=False)
panels={}
def panel(key,x,y,w,h,title,col=ink):
    global ax
    ax=fig.add_axes((x/W,1-(y+h)/H,w/W,h/H),label=key)
    ax.set_gid(key);panels[key]=ax
    ax.set(xlim=(0,w),ylim=(h,0));ax.axis('off')
    t(0,3.5,key,7.05,teal,b=True)
    t(11,3.5,title,6.8,col,b=True)
def section(k,y,s,n):
    fig.text(3/W,1-y/H,k,color=teal,va='center',weight='bold',fontsize=9.7)
    fig.text(15/W,1-y/H,s,color=ink,va='center',weight='bold',fontsize=8.65)
    fig.text(484/W,1-y/H,n,color=dim,va='center',ha='right',fontsize=6.15)
    fig.add_artist(plt.Line2D((3/W,484/W),[1-(y+6.2)/H]*2,transform=fig.transFigure,lw=.4,color=line))
def strip(x,u,y,v,h,c,alpha=.75):
    p=x+.43*(u-x);q=u-.43*(u-x)
    pts=[(x,y),(p,y),(q,v),(u,v),(u,v+h),(q,v+h),(p,y+h),(x,y+h),(x,y)]
    ax.add_patch(PathPatch(Curve(pts,[1,4,4,4,2,4,4,4,79]),fc=c,ec='none',alpha=alpha))
def river(tab,x,u,y,h,colors,space=1,node=1.7,hit=None):
    p,q=tab.sum(axis=1),tab.sum(axis=0)
    scale=(h-space*(len(p)-1))/p.sum()
    left,right=[y+np.arange(len(z))*space+np.r_[0,z.cumsum()[:-1]]*scale for z in (p,q)]
    ly,ry=left.copy(),right.copy()
    for i,j in np.ndindex(tab.shape):
        hh=tab[i,j]*scale
        if hh:strip(x+node,u-node,ly[i],ry[j],hh,teal if hit==(i,j) else colors[i],.98 if (i,j)==hit else .68)
        ly[i]+=hh;ry[j]+=hh
    for xx,yy,marg in [(x,left,p),(u-node,right,q)]:
        for i,n in enumerate(marg):r(xx,yy[i],node,n*scale,colors[i] if hit is None else '#53828A')
    return left+p*scale/2,right+q*scale/2
def key(x,y,c,lab,b=False):
    r(x,y-1.45,4.1,2.9,c);t(x+6,y,lab,5.7,dim,b=b)
section('A',6.2,'Annotation across nine datasets','42,481 cells     ·     79 dataset–type pairs     ·     5 test folds')
panel('a1',3,15,146,74,'Paired cell calls')
tab=joint(A.cells.out0,A.cells.out1,5)
for i,x in enumerate([100,144]):t(x,38.0,METHODS[i],6,MC[i],'right',True)
t(0,38,'Outcome',5.9,dim,b=True)
river(tab,0,144,10,22,states,.7,1.9)
t(72,24.8,f'{tab[3,3]:,}',6,ink,'center',True)
for j,name in enumerate(['Empty','Sole, wrong','Sole, correct','Multi, includes ref.','Multi, misses ref.']):
    y=44.6+j*6.55
    key(0,y,states[j],name)
    for i,x in enumerate([100,144]):t(x,y,f'{tab.sum(axis=1-i)[j]:,}',5.9,MC[i],'right',j==2)
panel('a2',156,15,328,74,'Dataset profiles')
for x,s in [(119,'Paired calls'),(204,'Candidate count'),(286,'Shared / exclusive')]:t(x,3.5,s,6.0,ink,'center',True)
t(0,11.6,'Dataset',5.8,dim,b=True);t(68,11.6,'Cells',5.8,dim,'right',True)
for x,j,ha in [(77,0,'left'),(160,1,'right')]:t(x,11.6,METHODS[j],5.75,MC[j],ha,True)
t(199,11.6,'Cumulative, 0–K (%)',5.65,dim,'center');t(235,11.6,'K',5.75,dim,'center')

for i,(ds,g) in enumerate(zip(DS,A.groups)):
    y=18.2+6.23*i
    if i%2==0:r(0,y-3,328,6,'#F2F6F7')
    r(.4,y-1.5,3,3,GRIDCOLS[i])
    t(5,y,ds,5.65);t(68,y,f'{len(g):,}',5.65,dim,'right')
    v=joint(np.minimum(g.w0,2),np.minimum(g.w1,2),3)
    river(v,77,160,y-2.3,4.6,[states[k] for k in [0,2,3]],0,1.6)
    K=g.truth.nunique()
    t(235,y,str(K),5.6,dim,'center')
    for m in range(2):
        cdf=np.bincount(g[f'w{m}'],minlength=K+1).cumsum()/len(g)
        ax.step(np.linspace(170,226,len(cdf)),y+2.1-4.2*cdf,where='post',lw=.5,color=MC[m],ls='-' if not m else '--')
        shared=78*g.shared.mean()/K;both=78*g[f'w{m}'].mean()/K
        v=y-2.0+2.4*m
        r(248,v,78,1.6,'#DDE6EA');r(248,v,shared,1.6,'#62A392');r(248+shared,v,both-shared,1.6,MC[m])
for x,k,s in [(76,0,'Empty'),(101,2,'Sole'),(122,3,'Multiple')]:key(x,74,states[k],s)
for m,x in enumerate((156,195)):
    l(x,74,x+12,74,MC[m],.75,ls='--' if m else '-')
    t(x+14,74,METHODS[m],5.65,MC[m])
t(244,74,'AUCell above',5.6,blue)
t(326,74,'scGate below',5.6,orange,'right')
key(246,11.6,'#62A392','Shared')
t(326,11.6,'Mean / K',5.75,dim,'right')
panel('a3',3,94,187,78,'Five test folds')
point(98,3.5,blue);t(102,3.5,'AUCell',5.9,blue,b=True)
point(139,3.5,'white','s',2.7,orange,.6);t(143,3.5,'scGate',5.9,orange,b=True)
for x,s in [(65,'Mixture'),(111,'Sole coverage'),(162,'Correct sole')]:t(x,11.2,s,5.75,dim,'center',True)
for i,name in enumerate(DS):
    y=23.6+i*5.95
    t(0,y,name,5.6)
    ax.add_patch(Polygon([(47,y+1.9),(65,y-2),(83,y+1.9)],fc='#F0F4F2',ec='#ABC0C6',lw=.32))
    for j,(_,f) in enumerate(A.groups[i].groupby('fold')):
        ps=[]
        for m in range(2):
            v=f[f'w{m}'];ps.append((47+36*((v>1).mean()+.5*v.eq(1).mean()),y+1.9-3.9*v.eq(1).mean()))
        l(*ps[0],*ps[1],w=.28)
        for m,(x,v) in enumerate(ps):point(x,v,['#1C5787','white'][m],['o','s'][m],1.65,MC[m],.32)
        for x,z in [(111,'one'),(162,'hit')]:
            xx=x+9.15*(j-2);cc=cmap(.5+.5*(f[z+'0'].mean()-f[z+'1'].mean()))
            if i==0:t(xx,17.3,str(j+1),5.6,dim,'center')
            r(xx-4.15,y-2.25,8.3,4.5,cc)
t(0,78,'AUCell − scGate (pp)',5.7,dim)
for j in range(62):r(101+j,76.4,1.03,2.9,cmap(j/61))
t(98,78,'−100',5.65,dim,'right');t(166,78,'+100',5.65,dim)
for idx in [0,1]:
    panel('a'+str(4+idx),197+147*idx,94,140,78,['Correct sole recovery','Recovery gap by abundance'][idx])
    x0=23;u=136;y=11;v=58
    if np.any(A.classes.n <= 0):raise ValueError('Log scale requires positive reference counts')
    xx=lambda h: x0+(u-x0)*((np.log10(h)-.65)/3.06 if idx else h)
    yy=lambda h:v-(v-y)*((h+1)/2 if idx else h)
    for h in ([-1,-.5,0,.5,1] if idx else [0,.25,.5,.75,1]):
        y0=yy(h)
        l(x0,y0,u,y0,'#9DB0B4' if h==0 else '#DDE5E7',.38)
        t(x0-3,y0,str(round(h*100)).replace('-','−'),5.6,dim,'right')
    l(x0,y,x0,v);l(x0,v,u,v)
    if not idx:l(x0,v,u,y,'#8A9DA2',.4,ls='--')
    for h in ([10,100,1000] if idx else [0,.25,.5,.75,1]):
        x=xx(h);t(x,64,f'{h:,}' if idx else str(round(h*100)),5.6,dim,'center')
    t(79,74,['AUCell (%)','Reference cells (log scale)'][idx],6,[blue,dim][idx],'center')
    t(-.6,34.7,['scGate (%)','Gap (pp)'][idx],5.8,[orange,dim][idx],'center',rotation=90,rotation_mode='anchor')
    cl=A.classes.sort_values('n',ascending=False)
    x=xx(cl.n if idx else cl.h0);q=yy(cl.h0-cl.h1 if idx else cl.h1)
    ax.scatter(x,q,s=8 if idx else 6+22*cl.n/cl.n.max(),c=np.array(GRIDCOLS)[cl.cohort],edgecolors='white',linewidths=.28,alpha=.88,zorder=3,clip_on=False)
    if not idx:
        n0=((cl.h0==0)&(cl.h1==0)).sum()
        t(27,16.6,'Human ductal',5.7);t(73,40.8,'Fetal quiescent',5.7)
        t(26,40.1,f'{n0} at (0, 0)',5.65,dim)
        l(60,19.8,63.5,23.9,dim,.42);l(63.5,36.8,71,40,dim,.42)
    else:
        t(68,18.6,'Astrocytes',5.6);t(99,52,'Human ductal',5.6);t(32,41,'Fetal quiescent',5.6)
        l(66.7,13.5,68.6,15.5,dim,.42);l(67,37.6,71.5,38,dim,.42);l(112,44,115,48.7,dim,.42)

section('B',180,'Human pancreatic cell types','Baron     ·     8,569 cells')
panel('b1',3,189,237,107,'Candidate membership')
t(0,11,'Reference',5.75,dim,b=True)
for m,x in enumerate([44,143]):
    poly=[(x,8),(x+6,8),(x,14)] if not m else [(x+6,8),(x,14),(x+6,14)]
    ax.add_patch(Polygon(poly,fc=MC[m],ec='none'))
    t(x+8,11,METHODS[m],5.85,MC[m],b=True)
    t(x+34,11,'0',5.6,dim,'right')
    for j in range(30):r(x+36+j,9.6,1.01,2.8,1-(1-np.array(to_rgb(MC[m])))*(.07+.93*j/29))
    t(x+68,11,'100%',5.6,dim)
for i in range(14):
    y=19+6.12*i
    t(37,y,NAMES[i],5.65,ink,'right',i in (1,3,5))
    t(47+14*i,105.4,ABBR[i],5.65,dim,'center')
    for j in range(14):
        x=40+j*14
        for m,tri in enumerate([[(x,y-2.86),(x+13.6,y-2.86),(x,y+2.86)],[(x+13.6,y-2.86),(x,y+2.86),(x+13.6,y+2.86)]]):
            p=B.inc[i,m,j]/B.n[i]
            ax.add_patch(Polygon(tri,fc=1-(1-np.array(to_rgb(MC[m])))*(.043+.957*p),ec='none'))
panel('b2',247,189,237,107,'Correct sole calls')
cc=[blue,teal,orange,'#DCE5E7']
for x,s,c in zip([92,133,158,201],['AUCell only','Both','scGate only','Neither'],cc):key(x,3.5,c,s)
for x,s in [(0,'Ref.'),(36,'Cells'),(43,'0'),(108,'50%'),(173,'100%')]:
    t(x,11,s,5.65,dim,'left' if x==0 else ('right' if x==36 else 'center'),True)
for m,x in enumerate((207,236)):t(x,11,METHODS[m],5.85,MC[m],'right',True)
for i in range(14):
    y=19+6.12*i
    t(0,y,ABBR[i],5.7,ink,b=i in (1,3,5))
    t(36,y,f'{B.n[i]:,}',5.7,dim,'right')
    cnt=np.bincount(B.joint[B.y==i],minlength=4)
    x=43
    for k,c in zip([1,3,2,0],cc):
        w=130*cnt[k]/B.n[i]
        r(x,y-2.0,w,4,c);x+=w
    for m,x in enumerate((207,236)):t(x,y,f'{B.correct[i,m]:,}',5.75,MC[m],'right',i in (1,3,5))
l(108,16,108,101,'white',.45)
t(108,105.4,'Reference cells (%)',5.75,dim,'center')
t(214,105.4,'Correct sole (n)',5.75,dim,'center')
panel('b3',3,300,481,45,'Paired candidate sets')
def separated(pts,lo,hi,step=6.2):
    p=np.maximum.accumulate(np.maximum(pts,lo)-np.arange(len(pts))*step)+np.arange(len(pts))*step
    return np.minimum.accumulate((np.minimum(p,hi)-np.arange(len(p))*step)[::-1])[::-1]+np.arange(len(p))*step
for idx,k in enumerate((1,3,5)):
    x=idx*162;u=x+29;v=x+125
    labels,tab=flows[k]
    hit=(int(k==1),0)
    t(x,12,NAMES[k],6.45,b=True)
    t(u,12,'AUCell',5.85,blue,b=True)
    t(v,12,'scGate',5.85,orange,'right',True)
    t(x+156,12,f'n = {B.n[k]:,}',5.65,dim,'right')
    left,right=river(tab,u,v,17,27,['#6588A8','#764B86','#B98749','#AABAC3'],1.2,2,hit)
    for m,pts in enumerate((left,right)):
        for j,(yy,y) in enumerate(zip(pts,separated(pts,19,42))):
            a,b=(u,u-3) if not m else (v,v+3)
            l(a,yy,b,y,'#768E99',.35)
            t(b+(-1 if not m else 1),y,labels[m][j],5.65,dim,'right' if not m else 'left')
    key(u+32,12,teal,f'{tab[hit]} cells',True)
    if idx:l(x-3,10,x-3,44)
panel('b4',3,349,237,54,'Candidate inclusion gaps')
for x,s,c in [(108,'AUCell higher',blue),(174,'scGate higher',orange)]:key(x,3.5,c,s)
for j,(title,pairs) in enumerate(edges.items()):
    x,u=[(18,82),(137,197)][j]
    t((x+u)/2,11,title,5.9,teal,'center',True)
    ids=[sorted(set(z)) for z in zip(*pairs)]
    pos=[dict(zip(arr,np.linspace(17.7,46.8,len(arr)))) for arr in ids]
    for i,k in pairs:
        a,b=pos[0][i],pos[1][k]
        ax.add_patch(PathPatch(Curve([(x,a),(x+24,a),(u-24,b),(u,b)],[1,4,4,4]),fc='none',ec=MC[int(gap[i,k]<0)],lw=3.5*abs(gap[i,k]),alpha=.74))
    for s,x0,d in [(0,x,-1),(1,u,1)]:
        for k,y in pos[s].items():
            point(x0,y,ink,'s',2.1)
            t(x0+3*d,y,NAMES[k],5.55,ink,'left' if s else 'right')
t(0,53,'Reference → candidate',5.7,dim)
for x,p in [(106,25),(167,100)]:
    l(x,53,x+17,53,dim,3.5*p/100)
    t(x+20,53,f'{p} pp',5.65,dim)
panel('b5',247,349,237,54,'Origins of sole calls')
for m,x in enumerate([31,136]):t(x+37,11,METHODS[m],6.1,MC[m],'center',True)
t(0,11,'Target',5.8,dim,b=True)
for k in range(1,7):
    y=17.6+(k-1)*5.85
    t(0,y,NAMES[k],5.7,b=k in (1,3,5))
    for m,x in enumerate((31,136)):
        counts=B.solo[:,m,k];n=counts.sum()
        t(x+98,y,str(n),5.75,MC[m],'right',k in (1,3,5))
        if n:
            for j,cnt in enumerate(counts):
                w=78*cnt/n;r(x,y-1.7,w,3.4,REFERENCE_COLORS[j]);x+=w
        else:l(x,y,x+78,y,'#889CA5',.5,ls=(0,(2,2)))
t(0,53,'Reference origin',5.75,dim,b=True)
for j in range(6):key(60+j*30,53,REFERENCE_COLORS[j],ABBR[j])


ref,mask,width,status,keep,xy,rna,var=C
section('C',411,'Endocrine annotation in PANCREAS',f'627 mapped cells    ·    PC1 ({var[0]:.1f}%) × PC2 ({var[1]:.1f}%)    ·    2,087 paired cells')
tmap=[ref[keep],width[0,keep],width[1,keep],rna,status[0,keep],status[1,keep]]
for j,title in enumerate(['Reference type','AUCell','scGate','Ins2 RNA','AUCell','scGate']):
    panel('c'+str(j+1),3+81*j,420,76,60,title,[ink,blue,orange,ink,blue,orange][j])
    t(75,3.5,['','Size','Size','','Status','Status'][j],5.65,dim,'right')
    val=tmap[j]
    pal=[TYPE_COLORS,WIDTH_COLORS,WIDTH_COLORS,RNA_COLORS,STATUS_COLORS,STATUS_COLORS][j]
    sym=['o^Ds','oDs^s','oDs^s','oD','oDs','oDs'][j]
    scale=33/np.ptp(xy,axis=0).max()
    xp=lambda v:39+(v-(xy[:,0].max()+xy[:,0].min())*.5)*scale
    yp=lambda v:26-(v-(xy[:,1].max()+xy[:,1].min())*.5)*scale
    x0,x1=xp(xy[:,0].min())-1.6,xp(xy[:,0].max())+1.6
    y0,y1=yp(xy[:,1].max())-1.5,yp(xy[:,1].min())+1.5
    dots=ax.scatter(xp(xy[:,0]),yp(xy[:,1]),s=1.8,c=np.array(pal)[val],edgecolors='none',alpha=.88)
    shapes=[MarkerStyle(v) for v in sym]
    paths=[a.get_path().transformed(a.get_transform()) for a in shapes]
    dots.set_paths([paths[i] for i in val])
    l(x0,y0,x0,y1);l(x0,y1,x1,y1)
    for a in (-10,0,10):
        x,y=xp(a),yp(a)
        l(x,y1,x,y1+1.1);l(x0-1.1,y,x0,y)
        if j==0:
            t(x,y1+4.7,str(a).replace('-','−'),5.55,dim,'center')
            t(x0-2.1,y,str(a).replace('-','−'),5.55,dim,'right')
    names=[TYPE_NAMES,['0','1','2','3','4'],['0','1','2','3','4'],['Zero','Positive'],['Absent','Multi','Sole'],['Absent','Multi','Sole']][j]
    for h,k in enumerate(np.unique(val)):
        x=2+38*(h%2);y=53.2+6.2*(h//2)
        point(x,y,pal[k],sym[k],2.8)
        s=names[k]+' '+('· ' if j in (1,2) else '')+str(sum(val==k))
        t(x+3.5,y,s,5.55,dim)
for i in [2,3]:
    panel('c'+str(i+5),3+137*(i-2),485,130,51,'Reference '+TYPE_NAMES[i])
    n=sum(ref==i);t(129,3.5,f'n = {n}',5.75,dim,'right')
    t(0,12,'AUCell',5.85,blue,b=True);t(130,12,'scGate',5.85,orange,'right',True)
    t(65,12,'Set size · cells',5.7,dim,'center')
    cnt=np.bincount(width[0,ref==i],minlength=5)
    assert cnt[3:].sum()==0 and (width[1,ref==i]==4).all()
    start=18;end=19.5;ys=[]
    for k,num in enumerate(cnt[:3]):
        h=28*num/n
        strip(28,102,start,end,h,WIDTH_COLORS[k])
        r(26,start,2,h,WIDTH_COLORS[k]);ys.append(start+h/2)
        start+=h+1.5;end+=h
    r(102,19.5,2,28,WIDTH_COLORS[4])
    for k,y in enumerate(separated(np.array(ys),20,47)):
        t(23,y,f'{k} · {cnt[k]}',5.9,ink,'right')
    t(107,33.5,f'4 · {n}',5.9,ink,b=True)
panel('c9',277,485,207,51,'Pre–β co-retention')
t(0,12,'Reference',5.8,dim,b=True)
for m,x in enumerate((56,136)):
    t(x+35,12,METHODS[m],6,MC[m],'center',True)
    for j,s in enumerate(TYPE_NAMES):
        v=mask[m,ref==j];n=len(v)
        y=18.8+7.65*j
        if not m:t(0,y,s,5.8)
        both=sum((v&12)==12);exact=sum(v==12)
        t(x+35,y,f'{both} / {n}',5.7,ink,'center')
        r(x,y+3.4,70,1.32,'#DCE5E7')
        r(x,y+3.4,70*both/n,1.32,'#47877B')
        r(x,y+3.4,70*exact/n,1.32,blue)
for x,c,k in [(0,blue,'Exact pair'),(63,'#47877B','In larger set'),(140,'#DCE5E7','At most one')]:key(x,50.2,c,k)
with ZipFile(sd/'SourceData_Fig4.zip','w',ZIP_DEFLATED) as z:
    for p in sorted(sd.glob('*.csv')):z.write(p,p.name)
    for p in sorted(DATA.glob('*')):z.write(p,'input/'+p.name)
    z.write(root/'metadata/input_hashes.json','input_hashes.json')
rows=[['a1','a2'],['a3','a4','a5'],['b1','b2'],['b4','b5'],['c1','c2','c3','c4','c5','c6'],['c7','c8','c9']]
fig.savefig(root/'Figure_4.pdf',metadata={'CreationDate':None})
fig.savefig(root/'Figure_4.svg',metadata={'Date':None})
fig.savefig(root/'Figure_4.png',dpi=600)
plt.close(fig)
